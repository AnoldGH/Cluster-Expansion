#include "graph.hpp"

#include <omp.h>

#include <algorithm>
#include <string>

#include "parallel_sort.hpp"

namespace {

// Maps original node ids to ranks: a direct table when ids are dense, else binary search.
struct IdMap {
    i64 lo = 0;
    std::vector<u32> table;
    const std::vector<i64>* ids = nullptr;
    u32 operator()(i64 x) const {
        if (!table.empty()) return table[x - lo];
        return u32(std::lower_bound(ids->begin(), ids->end(), x) - ids->begin());
    }
};

IdMap collect_ids(const std::vector<IdPair>& edges, const std::vector<IdPair>& membership,
                  std::vector<i64>& ids) {
    IdMap map;
    map.ids = &ids;
    if (edges.empty() && membership.empty()) return map;
    i64 lo = INT64_MAX, hi = INT64_MIN;
#pragma omp parallel for reduction(min : lo) reduction(max : hi)
    for (size_t i = 0; i < edges.size(); i++) {
        lo = std::min({lo, edges[i].a, edges[i].b});
        hi = std::max({hi, edges[i].a, edges[i].b});
    }
    for (auto& m : membership) {
        lo = std::min(lo, m.a);
        hi = std::max(hi, m.a);
    }
    const u64 span = u64(hi) - u64(lo) + 1;
    if (span <= 8 * (edges.size() + membership.size()) + 1000000) {
        map.lo = lo;
        std::vector<u32>& t = map.table;
        t.assign(span, 0);
#pragma omp parallel for
        for (size_t i = 0; i < edges.size(); i++) {
            __atomic_store_n(&t[edges[i].a - lo], 1u, __ATOMIC_RELAXED);
            __atomic_store_n(&t[edges[i].b - lo], 1u, __ATOMIC_RELAXED);
        }
        for (auto& m : membership) t[m.a - lo] = 1;
        for (u64 i = 0; i < span; i++)
            if (t[i]) {
                t[i] = u32(ids.size());
                ids.push_back(lo + i64(i));
            }
    } else {
        ids.reserve(2 * edges.size() + membership.size());
        for (auto& e : edges) {
            ids.push_back(e.a);
            ids.push_back(e.b);
        }
        for (auto& m : membership) ids.push_back(m.a);
        par_sort(ids.begin(), ids.end(), omp_get_max_threads());
        ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
        ids.shrink_to_fit();
    }
    if (ids.size() >= NONE) throw Error("too many nodes (limit 2^32 - 2)");
    return map;
}

}  // namespace

void build(std::vector<IdPair>&& edges, const std::vector<IdPair>& membership, NodeTable& t,
           Graph& g) {
    const IdMap map = collect_ids(edges, membership, t.node_id);
    const size_t n = t.node_id.size();

    for (auto& m : membership) t.cluster_id.push_back(m.b);
    std::sort(t.cluster_id.begin(), t.cluster_id.end());
    t.cluster_id.erase(std::unique(t.cluster_id.begin(), t.cluster_id.end()), t.cluster_id.end());
    t.raw_cluster.assign(n, NONE);
    t.cluster_size.assign(t.cluster_id.size(), 0);
    for (auto& m : membership) {
        u32 v = map(m.a);
        u32 c = u32(std::lower_bound(t.cluster_id.begin(), t.cluster_id.end(), m.b) -
                    t.cluster_id.begin());
        if (t.raw_cluster[v] == c) continue;  // repeated row
        if (t.raw_cluster[v] != NONE)
            throw Error("input clustering is not disjoint: node " + std::to_string(m.a) +
                        " is in more than one cluster");
        t.raw_cluster[v] = c;
        t.cluster_size[c]++;
    }

    // Compressed adjacency with both directions of every edge, then sort and deduplicate.
    std::vector<u64> off(n + 1, 0);
#pragma omp parallel for
    for (size_t i = 0; i < edges.size(); i++) {
        u32 a = map(edges[i].a), b = map(edges[i].b);
        edges[i] = {a, b};
        if (a == b) continue;
        __atomic_fetch_add(&off[a + 1], u64(1), __ATOMIC_RELAXED);
        __atomic_fetch_add(&off[b + 1], u64(1), __ATOMIC_RELAXED);
    }
    for (size_t v = 0; v < n; v++) off[v + 1] += off[v];
    std::vector<u32> adj(off[n]);
    {
        std::vector<u64> pos(off.begin(), off.end() - 1);
#pragma omp parallel for
        for (size_t i = 0; i < edges.size(); i++) {
            u32 a = u32(edges[i].a), b = u32(edges[i].b);
            if (a == b) continue;
            adj[__atomic_fetch_add(&pos[a], u64(1), __ATOMIC_RELAXED)] = b;
            adj[__atomic_fetch_add(&pos[b], u64(1), __ATOMIC_RELAXED)] = a;
        }
    }
    std::vector<IdPair>().swap(edges);

    g.off.assign(n + 1, 0);
#pragma omp parallel for schedule(dynamic, 1024)
    for (size_t v = 0; v < n; v++) {
        auto b = adj.begin() + off[v], e = adj.begin() + off[v + 1];
        std::sort(b, e);
        g.off[v + 1] = std::unique(b, e) - b;
    }
    for (size_t v = 0; v < n; v++) g.off[v + 1] += g.off[v];
    if (g.off[n] == off[n]) {
        g.adj.swap(adj);
        return;
    }
    // Compact in place: destinations never pass their sources.
    for (size_t v = 0; v < n; v++)
        std::copy(adj.begin() + off[v], adj.begin() + off[v] + (g.off[v + 1] - g.off[v]),
                  adj.begin() + g.off[v]);
    adj.resize(g.off[n]);
    g.adj.swap(adj);
}
