// Stage 1 of the program: the `dist` subcommand.
//
// Computes the distances from every candidate node to every cluster it is adjacent to, and
// saves them as histograms. This file decides what to compute and in which order, and saves
// the results. The actual work is in cluster_distances.cpp (one cluster) and bfs.cpp (the
// search). The vocabulary is defined at the top of cluster_distances.hpp.
//
// run_dist, at the end of the file, is the place to start reading.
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

// A cluster counts as "big" (see Schedule) if its estimated cost is more than MIN_BIG_COST
// and also more than 1/BIG_SHARE of what each thread would get in an even split of the
// total. These affect speed only, not results.
constexpr double MIN_BIG_COST = 1e6;
constexpr double BIG_SHARE = 4;

// Combines the results of all clusters into the form that is saved to disk, keeping only
// the candidates of one scope.
//
// Inputs:
//   index    used to look up the scope of each candidate
//   results  results[c] holds the distances to cluster c, for candidates of any scope
//   scope    which candidates to keep
//
// Histograms are renumbered, because each cluster numbers its own from 0 and some are not
// used by the chosen scope. Example: cluster 0 has 3 histograms, of which only 0 and 2
// belong to unclustered candidates. In the unclustered output they become 0 and 1, and the
// histograms of cluster 1 continue from 2.
PairStats collect(const ClusterIndex& index, const std::vector<ClusterResult>& results,
                  Scope scope) {
    PairStats stats;
    stats.cluster_off.push_back(0);
    stats.hist_off.push_back(0);
    std::vector<u32> new_index;  // new number of each histogram of this cluster, or NONE
    for (const ClusterResult& result : results) {
        new_index.assign(result.hists.size(), NONE);
        for (size_t j = 0; j < result.node.size(); j++) {
            if (index.scope(result.node[j]) != scope) continue;
            u32& hist_index = new_index[result.hist_index[j]];
            if (hist_index == NONE) {
                // First use of this histogram: append it and give it the next number.
                if (stats.hist_off.size() > NONE) throw Error("too many distinct histograms");
                hist_index = u32(stats.hist_off.size() - 1);
                const Hist& hist = result.hists[result.hist_index[j]];
                stats.hist.insert(stats.hist.end(), hist.begin(), hist.end());
                stats.hist_off.push_back(stats.hist.size());
            }
            stats.node.push_back(result.node[j]);
            stats.hist_index.push_back(hist_index);
        }
        stats.cluster_off.push_back(stats.node.size());
    }
    return stats;
}

// Escapes quotes and backslashes, so that a file path can be put in a JSON string.
std::string json_escape(const std::string& s) {
    std::string out;
    for (char ch : s) {
        if (ch == '"' || ch == '\\') out += '\\';
        out += ch;
    }
    return out;
}

// Writes meta.json, which tells people what a statistics directory was computed from. The
// program never reads it; it checks the hashes stored in the .bin files instead.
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

// Decides which scopes still have to be computed, given what the statistics directory
// already holds. Also creates the directory if it does not exist.
//
// `nodes` only needs its two hashes, which identify the input files.
//
//   directory holds               without --force          with --force
//   nothing                       compute everything       compute everything
//   results for the same inputs   compute what is missing  compute everything
//   results for other inputs      error                    delete them, compute everything
//
// "Everything" means the scopes requested with --scope.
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

// (Heuristic) Estimates how long each cluster will take, in arbitrary units. Used only to
// plan the order of the work.
//
//   cost = number of batches * size of the cluster (members + edges inside)
//
// The number of batches is estimated from the boundary edges, since the number of distinct
// attachment sets is not known yet. Clusters without candidates have cost 0.
std::vector<double> estimate_costs(const ClusterIndex& index) {
    const Graph& graph = index.graph;
    const u32 num_clusters = u32(index.member_off.size() - 1);
    std::vector<double> cost(num_clusters, 0);
#pragma omp parallel for schedule(dynamic, 64)
    for (u32 c = 0; c < num_clusters; c++) {
        u64 edges_inside = 0, boundary_edges = 0;
        for (u64 i = index.member_off[c]; i < index.member_off[c + 1]; i++) {
            const u32 member = index.members[i];
            for (u64 e = graph.off[member]; e < graph.off[member + 1]; e++) {
                const u32 neighbour = graph.adj[e];
                if (index.cluster[neighbour] == c)
                    edges_inside++;
                else if (index.wanted(neighbour))
                    boundary_edges++;
            }
        }
        if (boundary_edges)
            cost[c] = (double(boundary_edges) / BATCH_SIZE + 1) *
                      double(edges_inside + index.size(c));
    }
    return cost;
}

// The clusters that have candidates, split by how they should be run.
struct Schedule {
    std::vector<u32> big;    // run one at a time, using several threads for its batches
    std::vector<u32> small;  // run many at the same time, one thread each; costliest first
};

// Decides how to run each cluster.
//
// Running many clusters at once with one thread each is the most efficient, but does not
// suit very large clusters, for two reasons:
//   - time:   one thread would still be working on it long after the others have finished
//   - memory: each thread needs working memory proportional to the size of its cluster
// Clusters with either problem go into `big`.
//
// memory_budget is in bytes and covers the working memory of the search only.
Schedule make_schedule(const ClusterIndex& index, int threads, double memory_budget) {
    const std::vector<double> cost = estimate_costs(index);
    const double total_cost = std::accumulate(cost.begin(), cost.end(), 0.0);
    Schedule out;
    for (u32 c = 0; c < cost.size(); c++) {
        if (cost[c] == 0) continue;
        const bool takes_too_long =
            cost[c] > MIN_BIG_COST && cost[c] > total_cost / (BIG_SHARE * threads);
        const bool needs_too_much_memory =
            bfs_state_bytes(index.size(c)) * threads > memory_budget;
        const bool is_big = threads > 1 && (takes_too_long || needs_too_much_memory);
        (is_big ? out.big : out.small).push_back(c);
    }
    // Starting with the costliest avoids being left with a long one at the end.
    std::sort(out.small.begin(), out.small.end(), [&](u32 c1, u32 c2) {
        return cost[c1] != cost[c2] ? cost[c1] > cost[c2] : c1 < c2;
    });
    return out;
}

// Computes the distances for all clusters.
//
// Inputs:
//   index    the network organized by cluster
//   nodes    used only to print original cluster ids
//   threads  number of threads to use in total
//   mem_gb   the --mem-gb option: limit on the search's working memory
// Returns one result per cluster; it is empty for clusters without candidates.
std::vector<ClusterResult> compute_all(const ClusterIndex& index, const NodeTable& nodes,
                                       int threads, double mem_gb) {
    const double memory_budget = mem_gb * 1e9;
    const Schedule schedule = make_schedule(index, threads, memory_budget);
    const std::vector<u32>&big = schedule.big, &small = schedule.small;
    const double began = now_seconds();
    std::vector<ClusterResult> results(nodes.cluster_id.size());

    // Big clusters: one at a time, with as many threads as fit in the memory budget.
    for (u32 c : big) {
        const double threads_that_fit = memory_budget / bfs_state_bytes(index.size(c));
        const int threads_used = std::max(1, int(std::min(double(threads), threads_that_fit)));
        if (threads_used < threads)
            fprintf(stderr, "cluster %ld: %d of %d threads fit in --mem-gb %g\n",
                    long(nodes.cluster_id[c]), threads_used, threads, mem_gb);
        results[c] = compute_cluster_distances(index, c, threads_used);
    }

    // Small clusters: many at the same time, with one thread each.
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

    // Step 1: read the input files.
    NodeTable nodes;
    auto edges = read_pairs(o.edgelist, false, nodes.graph_hash);
    auto membership = read_pairs(o.clustering, true, nodes.clustering_hash);

    // Step 2: check if saved intermediate results are reusable.
    const ScopeSet todo = plan_reuse(o, nodes);
    if (todo.empty()) return;

    // Step 3: construct internal graph and cluster representations.
    Graph graph;
    build(std::move(edges), membership, nodes, graph);
    std::vector<IdPair>().swap(membership);  // releases the memory
    fprintf(stderr, "loaded %zu nodes, %zu edges, %zu clusters in %.1fs\n", nodes.node_id.size(),
            graph.adj.size() / 2, nodes.cluster_id.size(), now_seconds() - began);

    // Step 4: compute the distances.
    const ClusterIndex index = make_cluster_index(graph, nodes, todo);
    const std::vector<ClusterResult> results = compute_all(index, nodes, threads, o.mem_gb);

    // Step 5: save them, with one file per scope.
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
