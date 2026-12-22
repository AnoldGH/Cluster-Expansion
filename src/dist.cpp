// Stage 1: distance histograms for every (candidate node, adjacent cluster) pair.
//
// For x outside C with attachment set S = N(x) & C, every path from x inside C + {x}
// starts with an edge into S, so d(x, c) = 1 + d_C(S, c): one BFS in G[C] started from
// all of S. Candidates with equal S share one BFS, and up to 512 distinct attachment
// sets are traversed together, one bit each.
#include <omp.h>
#include <sys/stat.h>

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <numeric>

#include "common.hpp"

namespace {

// ---------- batched BFS ----------

template <int W>
struct Bits {
    u64 w[W];
    bool any() const {
        u64 x = 0;
        for (int i = 0; i < W; i++) x |= w[i];
        return x != 0;
    }
};

// Counts, for each bit position, how many added vectors have it set. Additions go into
// bit-sliced counters that are flushed every 255 additions, which avoids iterating over
// individual bits.
template <int W>
struct ColumnCounter {
    static constexpr int PLANES = 8;
    Bits<W> plane[PLANES];
    int pending = 0;
    std::vector<u32> total = std::vector<u32>(W * 64, 0);

    ColumnCounter() { memset(plane, 0, sizeof plane); }
    void add(Bits<W> carry) {
        for (int p = 0; p < PLANES && carry.any(); p++)
            for (int i = 0; i < W; i++) {
                u64 t = plane[p].w[i] & carry.w[i];
                plane[p].w[i] ^= carry.w[i];
                carry.w[i] = t;
            }
        if (++pending == 255) flush();
    }
    void flush() {
        if (!pending) return;
        for (int p = 0; p < PLANES; p++)
            for (int i = 0; i < W; i++)
                for (u64 x = plane[p].w[i]; x; x &= x - 1)
                    total[i * 64 + __builtin_ctzll(x)] += 1u << p;
        memset(plane, 0, sizeof plane);
        pending = 0;
    }
};

struct LocalGraph {
    std::vector<u64> off;
    std::vector<u32> adj;
    u32 n() const { return u32(off.size() - 1); }
};

using Hist = std::vector<u32>;  // [unreachable, count at 1, count at 2, ...]

// sources[k] = [begin, end) of the k-th attachment set, in local node indices.
struct Range {
    const u32 *begin, *end;
};

template <int W>
void bfs_batch(const LocalGraph& g, const Range* sources, u32 count, Hist* out) {
    const u32 n = g.n();
    std::vector<Bits<W>> seen(n, Bits<W>{}), cur(n, Bits<W>{}), next(n, Bits<W>{});
    std::vector<u32> frontier, touched;
    Bits<W> full{};
    for (u32 k = 0; k < count; k++) full.w[k / 64] |= u64(1) << (k % 64);

    u64 remaining = u64(n) * count;  // (member, candidate) pairs without a distance
    for (u32 k = 0; k < count; k++) {
        out[k].assign(2, 0);
        out[k][1] = u32(sources[k].end - sources[k].begin);
        remaining -= out[k][1];
        for (const u32* s = sources[k].begin; s != sources[k].end; s++) {
            if (!cur[*s].any()) frontier.push_back(*s);
            cur[*s].w[k / 64] |= u64(1) << (k % 64);
        }
    }
    for (u32 v : frontier) seen[v] = cur[v];

    while (remaining && !frontier.empty()) {
        ColumnCounter<W> counter;
        u64 work = 0;
        for (u32 v : frontier) work += g.off[v + 1] - g.off[v];
        touched.clear();
        if (work > g.adj.size() / 4) {
            // Pull: each unfinished member gathers from its neighbours.
            for (u32 u = 0; u < n; u++) {
                Bits<W> missing;
                for (int i = 0; i < W; i++) missing.w[i] = full.w[i] & ~seen[u].w[i];
                if (!missing.any()) continue;
                Bits<W> got{};
                for (u64 e = g.off[u]; e < g.off[u + 1]; e++) {
                    const Bits<W>& f = cur[g.adj[e]];
                    u64 lack = 0;
                    for (int i = 0; i < W; i++) {
                        got.w[i] |= f.w[i];
                        lack |= missing.w[i] & ~got.w[i];
                    }
                    if (!lack) break;
                }
                for (int i = 0; i < W; i++) got.w[i] &= missing.w[i];
                if (!got.any()) continue;
                next[u] = got;
                touched.push_back(u);
            }
        } else {
            // Push: frontier members scatter to their neighbours.
            for (u32 v : frontier)
                for (u64 e = g.off[v]; e < g.off[v + 1]; e++) {
                    const u32 u = g.adj[e];
                    u64 fresh = 0, had = 0;
                    for (int i = 0; i < W; i++) {
                        had |= next[u].w[i];
                        u64 x = cur[v].w[i] & ~seen[u].w[i];
                        next[u].w[i] |= x;
                        fresh |= x;
                    }
                    if (fresh && !had) touched.push_back(u);
                }
        }
        for (u32 v : frontier) cur[v] = Bits<W>{};
        for (u32 u : touched) {
            for (int i = 0; i < W; i++) seen[u].w[i] |= next[u].w[i];
            counter.add(next[u]);
        }
        cur.swap(next);
        frontier.swap(touched);
        counter.flush();
        for (u32 k = 0; k < count; k++)
            if (counter.total[k]) {
                out[k].push_back(counter.total[k]);
                remaining -= counter.total[k];
            }
    }
    for (u32 k = 0; k < count; k++) {
        u64 reached = 0;
        for (size_t d = 1; d < out[k].size(); d++) reached += out[k][d];
        out[k][0] = u32(n - reached);
    }
}

constexpr u32 BATCH = 512;

void bfs_any(const LocalGraph& g, const Range* s, u32 count, Hist* out) {
    if (count <= 64)
        bfs_batch<1>(g, s, count, out);
    else if (count <= 256)
        bfs_batch<4>(g, s, count, out);
    else
        bfs_batch<8>(g, s, count, out);
}

// ---------- per-cluster computation ----------

struct Context {
    const Graph& g;
    std::vector<u32> cluster;     // cluster of each node, singletons excluded
    std::vector<u64> member_off;  // members of cluster c: members[member_off[c] ..)
    std::vector<u32> members;
    std::vector<u32> local;       // position of a node within its cluster
    bool want_unclustered, want_clustered;

    bool wanted(u32 x) const { return cluster[x] == NONE ? want_unclustered : want_clustered; }
};

struct ClusterResult {
    std::vector<u32> node;        // candidates, increasing
    std::vector<u32> hist_index;  // into hists
    std::vector<Hist> hists;
};

ClusterResult process(const Context& cx, u32 c, int threads) {
    const u32* members = cx.members.data() + cx.member_off[c];
    const u32 n = u32(cx.member_off[c + 1] - cx.member_off[c]);

    LocalGraph lg;
    lg.off.assign(n + 1, 0);
    std::vector<u64> boundary;  // (candidate << 32) | local member
    for (u32 i = 0; i < n; i++) {
        const u32 v = members[i];
        for (u64 e = cx.g.off[v]; e < cx.g.off[v + 1]; e++) {
            const u32 x = cx.g.adj[e];
            if (cx.cluster[x] == c)
                lg.adj.push_back(cx.local[x]);
            else if (cx.wanted(x))
                boundary.push_back(u64(x) << 32 | i);
        }
        lg.off[i + 1] = lg.adj.size();
    }

    ClusterResult r;
    if (boundary.empty()) return r;
    par_sort(boundary.begin(), boundary.end(), threads);

    // Attachment set of candidate j is attach[start[j] .. start[j+1]).
    std::vector<u32> attach(boundary.size());
    std::vector<u64> start;
    for (size_t i = 0; i < boundary.size(); i++) {
        const u32 x = u32(boundary[i] >> 32);
        if (r.node.empty() || r.node.back() != x) {
            r.node.push_back(x);
            start.push_back(i);
        }
        attach[i] = u32(boundary[i]);
    }
    start.push_back(boundary.size());
    std::vector<u64>().swap(boundary);

    // Lexicographic order puts equal sets together, and sets sharing a first member
    // close to each other, so that batches have overlapping frontiers.
    auto range = [&](u32 j) { return Range{&attach[start[j]], attach.data() + start[j + 1]}; };
    std::vector<u32> order(r.node.size());
    std::iota(order.begin(), order.end(), 0u);

    auto less = [&](u32 a, u32 b) {
        Range p = range(a), q = range(b);
        return std::lexicographical_compare(p.begin, p.end, q.begin, q.end);
    };
    par_sort(order.begin(), order.end(), less, threads);

    std::vector<Range> distinct;
    r.hist_index.resize(order.size());
    for (u32 j : order) {
        Range p = range(j);
        if (distinct.empty() ||
            !std::equal(p.begin, p.end, distinct.back().begin, distinct.back().end))
            distinct.push_back(p);
        r.hist_index[j] = u32(distinct.size() - 1);
    }

    r.hists.resize(distinct.size());
    const i64 batches = i64((distinct.size() + BATCH - 1) / BATCH);
    const double began = now_seconds();
    double last = began;
    i64 done = 0;
#pragma omp parallel for schedule(dynamic) num_threads(threads) if (threads > 1)
    for (i64 b = 0; b < batches; b++) {
        const size_t lo = size_t(b) * BATCH;
        const u32 count = u32(std::min<size_t>(BATCH, distinct.size() - lo));
        bfs_any(lg, &distinct[lo], count, &r.hists[lo]);
        if (threads > 1) {
#pragma omp critical(progress)
            {
                done++;
                if (now_seconds() - last > 10) {
                    last = now_seconds();
                    fprintf(stderr, "  cluster of %u nodes: %ld of %ld batches after %.0fs\n", n,
                            long(done), long(batches), last - began);
                }
            }
        }
    }
    return r;
}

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
