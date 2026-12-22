// Stage 1: distance histograms for every (candidate node, adjacent cluster) pair.
//
// For x outside C with attachment set S = N(x) & C, every path from x inside C + {x}
// starts with an edge into S, so d(x, c) = 1 + d_C(S, c): one BFS in G[C] started from
// all of S. Candidates with equal S share one BFS, and up to 512 distinct attachment
// sets are traversed together, one bit each.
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

// Extracts the pairs of one scope from the per-cluster results.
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

}  // namespace

void run_dist(const DistOptions& o) {
    if (o.threads > 0) omp_set_num_threads(o.threads);
    const int threads = omp_get_max_threads();
    const double t0 = now_seconds();

    NodeTable nodes;
    auto edges = read_pairs(o.edgelist, false, nodes.graph_hash);
    auto membership = read_pairs(o.clustering, true, nodes.clustering_hash);

    // Check if saved intermediate results are reusable
    if (mkdir(o.stats_dir.c_str(), 0777) != 0 && errno != EEXIST)
        throw Error("cannot create " + o.stats_dir + ": " + strerror(errno));
    ScopeSet todo = o.scopes;
    u64 graph_hash, clustering_hash;
    if (peek_hashes(nodes_path(o.stats_dir), graph_hash, clustering_hash)) {
        const bool same =
            graph_hash == nodes.graph_hash && clustering_hash == nodes.clustering_hash;
        if (!same && !o.force)
            throw Error(o.stats_dir +
                        " holds distances for a different network or clustering; use another "
                        "--stats-dir, or --force to replace them");
        if (!same)
            for (Scope s : ALL_SCOPES) remove(pairs_path(o.stats_dir, s).c_str());
        for (Scope s : ALL_SCOPES)
            if (same && !o.force && file_exists(pairs_path(o.stats_dir, s))) {
                if (todo.has(s))
                    fprintf(stderr, "%s already computed, reusing\n",
                            pairs_path(o.stats_dir, s).c_str());
                todo.remove(s);
            }
        if (todo.empty()) return;
    }

    // Construct internal graph and cluster representations
    Graph graph;
    build(std::move(edges), membership, nodes, graph);
    std::vector<IdPair>().swap(membership);
    const u32 n = u32(nodes.node_id.size()), k = u32(nodes.cluster_id.size());
    fprintf(stderr, "loaded %u nodes, %zu edges, %u clusters in %.1fs\n", n,
            graph.adj.size() / 2, k, now_seconds() - t0);

    ClusterIndex index{graph, {}, {}, {}, {}, todo};
    index.cluster.resize(n);
    index.local.assign(n, 0);
    index.member_off.assign(k + 1, 0);
    for (u32 v = 0; v < n; v++) {
        index.cluster[v] = nodes.core_cluster(v);
        if (index.cluster[v] != NONE) index.member_off[index.cluster[v] + 1]++;
    }
    for (u32 c = 0; c < k; c++) index.member_off[c + 1] += index.member_off[c];
    index.members.resize(index.member_off[k]);
    {
        std::vector<u64> pos(index.member_off.begin(), index.member_off.end() - 1);
        for (u32 v = 0; v < n; v++) {
            const u32 c = index.cluster[v];
            if (c == NONE) continue;
            index.local[v] = u32(pos[c] - index.member_off[c]);
            index.members[pos[c]++] = v;
        }
    }

    // (Heuristic) Estimated cost per cluster: number of batches times the size of G[C].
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
        cost[c] = boundary ? (double(boundary) / BATCH_SIZE + 1) *
                                 double(inside + index.member_off[c + 1] - index.member_off[c])
                           : 0;
    }
    const double total = std::accumulate(cost.begin(), cost.end(), 0.0);

    // Clusters that would dominate a thread, or whose BFS state is large, run one at a
    // time with their batches in parallel. The rest run one per thread, largest first.
    const double budget = o.mem_gb * 1e9;
    auto state_bytes = [&](u32 c) {
        return 3.0 * (BATCH_SIZE / 8) * double(index.member_off[c + 1] - index.member_off[c]);
    };
    std::vector<u32> big, small;
    for (u32 c = 0; c < k; c++) {
        if (cost[c] == 0) continue;
        const bool dominant = cost[c] > 1e6 && cost[c] > total / (4.0 * threads);
        (threads > 1 && (dominant || state_bytes(c) * threads > budget) ? big : small).push_back(c);
    }
    std::sort(small.begin(), small.end(), [&](u32 a, u32 b) {
        return cost[a] != cost[b] ? cost[a] > cost[b] : a < b;
    });
    const double t1 = now_seconds();
    std::vector<ClusterResult> results(k);
    for (u32 c : big) {
        const int fit = std::max(1, int(std::min(double(threads), budget / state_bytes(c))));
        if (fit < threads)
            fprintf(stderr, "cluster %ld: %d of %d threads fit in --mem-gb %g\n",
                    long(nodes.cluster_id[c]), fit, threads, o.mem_gb);
        results[c] = compute_cluster_distances(index, c, fit);
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < small.size(); i++)
        results[small[i]] = compute_cluster_distances(index, small[i], 1);
    fprintf(stderr, "distances for %zu clusters (%zu run with parallel batches) in %.1fs\n",
            big.size() + small.size(), big.size(), now_seconds() - t1);

    save_nodes(o.stats_dir, nodes);
    write_meta(o, nodes, graph);
    for (Scope scope : ALL_SCOPES) {
        if (!todo.has(scope)) continue;
        PairStats s = collect(index, results, scope);
        save_pairs(o.stats_dir, scope, nodes, s);
        fprintf(stderr, "%s: %zu pairs, %zu distinct histograms\n",
                pairs_path(o.stats_dir, scope).c_str(), s.node.size(), s.hist_off.size() - 1);
    }
    fprintf(stderr, "total %.1fs\n", now_seconds() - t0);
}
