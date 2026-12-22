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
PairStats collect(const Context& cx, const std::vector<ClusterResult>& results, bool clustered) {
    PairStats s;
    s.cluster_off.push_back(0);
    s.hist_off.push_back(0);
    std::vector<u32> remap;
    for (const ClusterResult& r : results) {
        remap.assign(r.hists.size(), NONE);
        for (size_t j = 0; j < r.node.size(); j++) {
            if ((cx.cluster[r.node[j]] != NONE) != clustered) continue;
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
void write_meta(const DistOptions& o, const NodeTable& t, const Graph& g) {
    const std::string path = o.stats_dir + "/meta.json";
    FILE* f = fopen(path.c_str(), "w");
    if (!f) throw Error("cannot write " + path);
    fprintf(f,
            "{\n  \"edgelist\": \"%s\",\n  \"clustering\": \"%s\",\n"
            "  \"edgelist_hash\": \"%016lx\",\n  \"clustering_hash\": \"%016lx\",\n"
            "  \"nodes\": %zu,\n  \"edges\": %zu,\n  \"clusters\": %zu,\n"
            "  \"distance\": \"unweighted shortest path inside C + {x}\"\n}\n",
            json_escape(o.edgelist).c_str(), json_escape(o.clustering).c_str(), t.graph_hash,
            t.clustering_hash, t.node_id.size(), g.adj.size() / 2, t.cluster_id.size());
    if (fclose(f) != 0) throw Error("cannot write " + path);
}

}  // namespace

void run_dist(const DistOptions& o) {
    if (o.threads > 0) omp_set_num_threads(o.threads);
    const int threads = omp_get_max_threads();
    const double t0 = now_seconds();

    NodeTable t;
    auto edges = read_pairs(o.edgelist, false, t.graph_hash);
    auto membership = read_pairs(o.clustering, true, t.clustering_hash);

    // Check if saved intermediate results are reusable
    if (mkdir(o.stats_dir.c_str(), 0777) != 0 && errno != EEXIST)
        throw Error("cannot create " + o.stats_dir + ": " + strerror(errno));
    bool todo[2] = {o.unclustered, o.clustered};
    u64 gh, ch;
    if (peek_hashes(nodes_path(o.stats_dir), gh, ch)) {
        const bool same = gh == t.graph_hash && ch == t.clustering_hash;
        if (!same && !o.force)
            throw Error(o.stats_dir +
                        " holds distances for a different network or clustering; use another "
                        "--stats-dir, or --force to replace them");
        if (!same)
            for (bool k : {false, true}) remove(pairs_path(o.stats_dir, k).c_str());
        for (bool k : {false, true})
            if (same && !o.force && file_exists(pairs_path(o.stats_dir, k))) {
                if (todo[k])
                    fprintf(stderr, "%s already computed, reusing\n",
                            pairs_path(o.stats_dir, k).c_str());
                todo[k] = false;
            }
        if (!todo[0] && !todo[1]) return;
    }

    // Construct internal graph and cluster representations
    Graph g;
    build(std::move(edges), membership, t, g);
    std::vector<IdPair>().swap(membership);
    const u32 n = u32(t.node_id.size()), k = u32(t.cluster_id.size());
    fprintf(stderr, "loaded %u nodes, %zu edges, %u clusters in %.1fs\n", n, g.adj.size() / 2, k,
            now_seconds() - t0);

    Context cx{g, {}, {}, {}, {}, todo[0], todo[1]};
    cx.cluster.resize(n);
    cx.local.assign(n, 0);
    cx.member_off.assign(k + 1, 0);
    for (u32 v = 0; v < n; v++) {
        cx.cluster[v] = t.core_cluster(v);
        if (cx.cluster[v] != NONE) cx.member_off[cx.cluster[v] + 1]++;
    }
    for (u32 c = 0; c < k; c++) cx.member_off[c + 1] += cx.member_off[c];
    cx.members.resize(cx.member_off[k]);
    {
        std::vector<u64> pos(cx.member_off.begin(), cx.member_off.end() - 1);
        for (u32 v = 0; v < n; v++) {
            const u32 c = cx.cluster[v];
            if (c == NONE) continue;
            cx.local[v] = u32(pos[c] - cx.member_off[c]);
            cx.members[pos[c]++] = v;
        }
    }

    // (Heuristic) Estimated cost per cluster: number of batches times the size of G[C].
    std::vector<double> cost(k, 0);
#pragma omp parallel for schedule(dynamic, 64)
    for (u32 c = 0; c < k; c++) {
        u64 inside = 0, boundary = 0;
        for (u64 i = cx.member_off[c]; i < cx.member_off[c + 1]; i++) {
            const u32 v = cx.members[i];
            for (u64 e = g.off[v]; e < g.off[v + 1]; e++) {
                const u32 x = g.adj[e];
                if (cx.cluster[x] == c)
                    inside++;
                else if (cx.wanted(x))
                    boundary++;
            }
        }
        cost[c] = boundary ? (double(boundary) / BATCH + 1) *
                                 double(inside + cx.member_off[c + 1] - cx.member_off[c])
                           : 0;
    }
    const double total = std::accumulate(cost.begin(), cost.end(), 0.0);

    // Clusters that would dominate a thread, or whose BFS state is large, run one at a
    // time with their batches in parallel. The rest run one per thread, largest first.
    const double budget = o.mem_gb * 1e9;
    auto state_bytes = [&](u32 c) {
        return 3.0 * (BATCH / 8) * double(cx.member_off[c + 1] - cx.member_off[c]);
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
                    long(t.cluster_id[c]), fit, threads, o.mem_gb);
        results[c] = process(cx, c, fit);
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < small.size(); i++) results[small[i]] = process(cx, small[i], 1);
    fprintf(stderr, "distances for %zu clusters (%zu run with parallel batches) in %.1fs\n",
            big.size() + small.size(), big.size(), now_seconds() - t1);

    save_nodes(o.stats_dir, t);
    write_meta(o, t, g);
    for (bool scope : {false, true}) {
        if (!todo[scope]) continue;
        PairStats s = collect(cx, results, scope);
        save_pairs(o.stats_dir, scope, t, s);
        fprintf(stderr, "%s: %zu pairs, %zu distinct histograms\n",
                pairs_path(o.stats_dir, scope).c_str(), s.node.size(), s.hist_off.size() - 1);
    }
    fprintf(stderr, "total %.1fs\n", now_seconds() - t0);
}
