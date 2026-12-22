// Builds the internal network and clustering. `build`, at the end of the file, runs:
//   collect_ids       find all nodes and number them
//   build_clustering  number the clusters and record who is in which
//   build_adjacency   turn the edge rows into neighbour lists
#include "graph/graph.hpp"

#include <omp.h>

#include <algorithm>
#include <string>

#include "common/parallel_sort.hpp"

namespace {

// Converts original node ids to internal numbers. Usage: u32 v = map(original_id);
// The id must exist.
//
// Looks the id up in a table if there is one, and otherwise searches the sorted list of ids.
struct IdMap {
    i64 lowest = 0;
    std::vector<u32> table;  // table[id - lowest] is the internal number; may be empty
    const std::vector<i64>* ids = nullptr;  // all original ids, increasing
    u32 operator()(i64 id) const {
        if (!table.empty()) return table[id - lowest];
        return u32(std::lower_bound(ids->begin(), ids->end(), id) - ids->begin());
    }
};

// Finds all nodes that occur in the input, and numbers them.
//
// Inputs: the rows of both files.
// Outputs:
//   ids           the distinct node ids in increasing order; ids[v] belongs to node v
//   return value  the conversion in the other direction. It refers to `ids`, which must
//                 therefore stay where it is.
IdMap collect_ids(const std::vector<augment::Row>& edges, const std::vector<augment::Row>& membership,
                  std::vector<i64>& ids) {
    IdMap map;
    map.ids = &ids;
    if (edges.empty() && membership.empty()) return map;

    // Step 1: find the lowest and highest id.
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

    // Step 2: a table over the whole range of ids is the fastest, but wastes memory if the
    // range is mostly gaps. In that case, sort the ids instead.
    // A span covering every signed 64-bit value wraps to zero. Use sorted IDs then.
    if (span != 0 && span <= 8 * (edges.size() + membership.size()) + 1000000) {
        map.lowest = lo;
        std::vector<u32>& table = map.table;
        // First mark the ids that occur with 1, then replace each mark by the next number.
        table.assign(span, 0);
#pragma omp parallel for
        for (size_t i = 0; i < edges.size(); i++) {
            __atomic_store_n(&table[edges[i].a - lo], 1u, __ATOMIC_RELAXED);
            __atomic_store_n(&table[edges[i].b - lo], 1u, __ATOMIC_RELAXED);
        }
        for (auto& m : membership) table[m.a - lo] = 1;
        for (u64 i = 0; i < span; i++)
            if (table[i]) {
                table[i] = u32(ids.size());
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

// Numbers the clusters and records the cluster of every node.
//
// Inputs:
//   membership  (node, cluster) rows with original ids
//   map         converts node ids
// Output: the cluster fields of `nodes`. Its node_id field must already be filled in.
void build_clustering(const std::vector<augment::Row>& membership, const IdMap& map, NodeTable& nodes) {
    for (auto& m : membership) nodes.cluster_id.push_back(m.b);
    std::sort(nodes.cluster_id.begin(), nodes.cluster_id.end());
    nodes.cluster_id.erase(std::unique(nodes.cluster_id.begin(), nodes.cluster_id.end()),
                           nodes.cluster_id.end());
    nodes.raw_cluster.assign(nodes.node_id.size(), NONE);
    nodes.cluster_size.assign(nodes.cluster_id.size(), 0);
    for (auto& m : membership) {
        u32 v = map(m.a);
        u32 c = u32(std::lower_bound(nodes.cluster_id.begin(), nodes.cluster_id.end(), m.b) -
                    nodes.cluster_id.begin());
        if (nodes.raw_cluster[v] == c) continue;  // repeated row
        if (nodes.raw_cluster[v] != NONE)
            throw Error("input clustering is not disjoint: node " + std::to_string(m.a) +
                        " is in more than one cluster");
        nodes.raw_cluster[v] = c;
        nodes.cluster_size[c]++;
    }
}

// Turns the edge rows into neighbour lists, without self-loops and duplicate edges.
//
// Inputs:
//   edges  (source, target) rows with original ids. Overwritten, then released.
//   map    converts node ids
//   n      number of nodes
// Output: graph
void build_adjacency(std::vector<augment::Row>&& edges, const IdMap& map, size_t n, Graph& graph) {
    // Step 1: count the neighbours of each node v in off[v + 1], then add up the counts so
    // that off[v] is where the list of v starts. Several threads may count for the same node,
    // so the additions are atomic. Also converts the ids of all edges.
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

    // Step 2: write each edge into the lists of both its ends.
    std::vector<u32> adj(off[n]);
    {
        std::vector<u64> next_free(off.begin(), off.end() - 1);
#pragma omp parallel for
        for (size_t i = 0; i < edges.size(); i++) {
            u32 a = u32(edges[i].a), b = u32(edges[i].b);
            if (a == b) continue;
            adj[__atomic_fetch_add(&next_free[a], u64(1), __ATOMIC_RELAXED)] = b;
            adj[__atomic_fetch_add(&next_free[b], u64(1), __ATOMIC_RELAXED)] = a;
        }
    }
    std::vector<augment::Row>().swap(edges);  // releases the memory

    // Step 3: sort each list and move duplicates out of the way. graph.off first holds the
    // number of neighbours that remain, then the new starting positions.
    graph.off.assign(n + 1, 0);
#pragma omp parallel for schedule(dynamic, 1024)
    for (size_t v = 0; v < n; v++) {
        auto b = adj.begin() + off[v], e = adj.begin() + off[v + 1];
        std::sort(b, e);
        graph.off[v + 1] = std::unique(b, e) - b;
    }
    for (size_t v = 0; v < n; v++) graph.off[v + 1] += graph.off[v];
    if (graph.off[n] == off[n]) {
        graph.adj.swap(adj);
        return;
    }

    // Step 4: close the gaps left by the duplicates. Lists only ever move towards the start,
    // so going through them in order never overwrites one that is still needed.
    for (size_t v = 0; v < n; v++)
        std::copy(adj.begin() + off[v], adj.begin() + off[v] + (graph.off[v + 1] - graph.off[v]),
                  adj.begin() + graph.off[v]);
    adj.resize(graph.off[n]);
    graph.adj.swap(adj);
}

}  // namespace

void build(std::vector<augment::Row>&& edges, const std::vector<augment::Row>& membership, NodeTable& nodes,
           Graph& graph) {
    const IdMap map = collect_ids(edges, membership, nodes.node_id);
    build_clustering(membership, map, nodes);
    build_adjacency(std::move(edges), map, nodes.node_id.size(), graph);
}
