// Stage 1: distance histograms for every (candidate node, adjacent cluster) pair.
//
// For x outside C with attachment set S = N(x) & C, every path from x inside C + {x}
// starts with an edge into S, so d(x, c) = 1 + d_C(S, c): one BFS in G[C] started from
// all of S. Candidates with equal S share one BFS, and up to 512 distinct attachment
// sets are traversed together, one bit each.
//
// This file plans and saves the work. See cluster_distances.cpp for one cluster and bfs.cpp
// for the search.
#include "dist.hpp"

#include <omp.h>
#include <sys/stat.h>

#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <numeric>

#include "cluster_distances.hpp"
#include "store.hpp"

namespace {

// Tuning: a cluster runs with parallel batches if its estimated cost exceeds both
// MIN_BIG_COST and 1/BIG_SHARE of an even split of the work across threads.
constexpr double MIN_BIG_COST = 1e6;
constexpr double BIG_SHARE = 4;

// Extracts the pairs of one scope from the per-cluster results. Only histograms used by
// that scope are kept, renumbered in order of first use.
PairStats collect(const ClusterIndex& index, const std::vector<ClusterResult>& results,
                  Scope scope) {
    PairStats s;
    s.cluster_off.push_back(0);
    s.hist_off.push_back(0);
    std::vector<u32> remap;
    for (const ClusterResult& r : results) {
        remap.assign(r.hists.size(), NONE);
        for (size_t j = 0; j < r.node.size(); j++) {
            if (index.scope(r.node[j]) != scope) continue;
            u32& h = remap[r.hist_index[j]];
            if (h == NONE) {
                if (s.hist_off.size() > NONE) throw Error("too many distinct histograms");
                h = u32(s.hist_off.size() - 1);
                const Hist& src = r.hists[r.hist_index[j]];
                s.hist.insert(s.hist.end(), src.begin(), src.end());
                s.hist_off.push_back(s.hist.size());
            }
            s.node.push_back(r.node[j]);
            s.hist_index.push_back(h);
        }
        s.cluster_off.push_back(s.node.size());
    }
    return s;
}

std::string json_escape(const std::string& s) {
    std::string out;
    for (char ch : s) {
        if (ch == '"' || ch == '\\') out += '\\';
        out += ch;
    }
    return out;
}

// For people only; the program itself relies on the headers of the .bin files.
void write_meta(const DistOptions& o, const NodeTable& nodes, const Graph& graph) {
    const std::string path = o.stats_dir + "/meta.json";
    FILE* f = fopen(path.c_str(), "w");
    if (!f) throw Error("cannot write " + path);
    fprintf(f,
            "{\n  \"edgelist\": \"%s\",\n  \"clustering\": \"%s\",\n"
            "  \"edgelist_hash\": \"%016lx\",\n  \"clustering_hash\": \"%016lx\",\n"
            "  \"nodes\": %zu,\n  \"edges\": %zu,\n  \"clusters\": %zu,\n"
            "  \"distance\": \"unweighted shortest path inside C + {x}\"\n}\n",
            json_escape(o.edgelist).c_str(), json_escape(o.clustering).c_str(), nodes.graph_hash,
            nodes.clustering_hash, nodes.node_id.size(), graph.adj.size() / 2,
            nodes.cluster_id.size());
    if (fclose(f) != 0) throw Error("cannot write " + path);
}

// Creates the statistics directory if needed and returns the scopes that still have to be
// computed. With --force, removes results that belong to other inputs.
ScopeSet plan_reuse(const DistOptions& o, const NodeTable& nodes) {
    if (mkdir(o.stats_dir.c_str(), 0777) != 0 && errno != EEXIST)
        throw Error("cannot create " + o.stats_dir + ": " + strerror(errno));

    ScopeSet todo = o.scopes;
    u64 graph_hash, clustering_hash;
    if (!peek_hashes(nodes_path(o.stats_dir), graph_hash, clustering_hash)) return todo;

    const bool same_inputs =
        graph_hash == nodes.graph_hash && clustering_hash == nodes.clustering_hash;
    if (!same_inputs) {
        if (!o.force)
            throw Error(o.stats_dir +
                        " holds distances for a different network or clustering; use another "
                        "--stats-dir, or --force to replace them");
        for (Scope s : ALL_SCOPES) remove(pairs_path(o.stats_dir, s).c_str());
        return todo;
    }
    if (o.force) return todo;
    for (Scope s : ALL_SCOPES) {
        const std::string path = pairs_path(o.stats_dir, s);
        if (!todo.has(s) || !file_exists(path)) continue;
        fprintf(stderr, "%s already computed, reusing\n", path.c_str());
        todo.remove(s);
    }
    return todo;
}

// (Heuristic) Estimated cost per cluster: number of batches times the size of G[C].
// Zero for clusters without candidates.
std::vector<double> estimate_costs(const ClusterIndex& index) {
    const Graph& graph = index.graph;
    const u32 k = u32(index.member_off.size() - 1);
    std::vector<double> cost(k, 0);
#pragma omp parallel for schedule(dynamic, 64)
    for (u32 c = 0; c < k; c++) {
        u64 inside = 0, boundary = 0;
        for (u64 i = index.member_off[c]; i < index.member_off[c + 1]; i++) {
            const u32 v = index.members[i];
            for (u64 e = graph.off[v]; e < graph.off[v + 1]; e++) {
                const u32 x = graph.adj[e];
                if (index.cluster[x] == c)
                    inside++;
                else if (index.wanted(x))
                    boundary++;
            }
        }
        if (boundary)
            cost[c] = (double(boundary) / BATCH_SIZE + 1) * double(inside + index.size(c));
    }
    return cost;
}

struct Schedule {
    std::vector<u32> big;    // one at a time, batches in parallel
    std::vector<u32> small;  // one per thread, most expensive first
};

// Running one cluster per thread is the most efficient, but fails for very large clusters:
// one of them can keep a single thread busy long after the others finish, and each thread's
// BFS state is proportional to the cluster size. Those run one at a time with their batches
// in parallel instead.
Schedule make_schedule(const ClusterIndex& index, int threads, double memory_budget) {
    const std::vector<double> cost = estimate_costs(index);
    const double total = std::accumulate(cost.begin(), cost.end(), 0.0);
    Schedule out;
    for (u32 c = 0; c < cost.size(); c++) {
        if (cost[c] == 0) continue;
        const bool dominant =
            cost[c] > MIN_BIG_COST && cost[c] > total / (BIG_SHARE * threads);
        const bool large = bfs_state_bytes(index.size(c)) * threads > memory_budget;
        (threads > 1 && (dominant || large) ? out.big : out.small).push_back(c);
    }
    std::sort(out.small.begin(), out.small.end(), [&](u32 a, u32 b) {
        return cost[a] != cost[b] ? cost[a] > cost[b] : a < b;
    });
    return out;
}

// Results by cluster. Big clusters use as many threads as fit in `mem_gb`.
std::vector<ClusterResult> compute_all(const ClusterIndex& index, const NodeTable& nodes,
                                       int threads, double mem_gb) {
    const double budget = mem_gb * 1e9;
    const Schedule schedule = make_schedule(index, threads, budget);
    const std::vector<u32>&big = schedule.big, &small = schedule.small;
    const double began = now_seconds();
    std::vector<ClusterResult> results(nodes.cluster_id.size());
    for (u32 c : big) {
        const double fitting = budget / bfs_state_bytes(index.size(c));
        const int use = std::max(1, int(std::min(double(threads), fitting)));
        if (use < threads)
            fprintf(stderr, "cluster %ld: %d of %d threads fit in --mem-gb %g\n",
                    long(nodes.cluster_id[c]), use, threads, mem_gb);
        results[c] = compute_cluster_distances(index, c, use);
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < small.size(); i++)
        results[small[i]] = compute_cluster_distances(index, small[i], 1);
    fprintf(stderr, "distances for %zu clusters (%zu run with parallel batches) in %.1fs\n",
            big.size() + small.size(), big.size(), now_seconds() - began);
    return results;
}

}  // namespace

void run_dist(const DistOptions& o) {
    if (o.threads > 0) omp_set_num_threads(o.threads);
    const int threads = omp_get_max_threads();
    const double began = now_seconds();

    NodeTable nodes;
    auto edges = read_pairs(o.edgelist, false, nodes.graph_hash);
    auto membership = read_pairs(o.clustering, true, nodes.clustering_hash);

    // Check if saved intermediate results are reusable
    const ScopeSet todo = plan_reuse(o, nodes);
    if (todo.empty()) return;

    // Construct internal graph and cluster representations
    Graph graph;
    build(std::move(edges), membership, nodes, graph);
    std::vector<IdPair>().swap(membership);
    fprintf(stderr, "loaded %zu nodes, %zu edges, %zu clusters in %.1fs\n", nodes.node_id.size(),
            graph.adj.size() / 2, nodes.cluster_id.size(), now_seconds() - began);

    const ClusterIndex index = make_cluster_index(graph, nodes, todo);
    const std::vector<ClusterResult> results = compute_all(index, nodes, threads, o.mem_gb);

    save_nodes(o.stats_dir, nodes);
    write_meta(o, nodes, graph);
    for (Scope scope : ALL_SCOPES) {
        if (!todo.has(scope)) continue;
        const PairStats stats = collect(index, results, scope);
        save_pairs(o.stats_dir, scope, nodes, stats);
        fprintf(stderr, "%s: %zu pairs, %zu distinct histograms\n",
                pairs_path(o.stats_dir, scope).c_str(), stats.node.size(),
                stats.hist_off.size() - 1);
    }
    fprintf(stderr, "total %.1fs\n", now_seconds() - began);
}
