#pragma once
#include "graph/graph.hpp"
#include "distance/pair_stats.hpp"
#include "distance/statistic.hpp"

// One node being added to one cluster, with its distance to that cluster. The node and the
// cluster are internal numbers, not original ids.
struct IndexedAddition {
    u32 node, cluster;
    double dist;
};

struct Selection {
    std::vector<IndexedAddition> added;
    size_t tied = 0;
};

// Pass only unclustered candidates to the disjoint policy.
Selection select_disjoint(const NodeTable& nodes, const PairStats& unclustered,
                          const Statistic& stat, double threshold, u64 seed);

// Call once per candidate scope, appending to the same result.
void append_overlap(Selection& result, const PairStats& stats,
                    const Statistic& stat, double threshold);

// Emit original IDs, preserving input singletons only if they did not join a core.
template <class Emit>
void for_each_membership(const NodeTable& nodes, const Selection& result, Emit emit) {
    std::vector<bool> joined(nodes.node_id.size(), false);
    for (const auto& a : result.added) joined[a.node] = true;
    for (u32 v = 0; v < joined.size(); ++v) {
        const u32 c = nodes.raw_cluster[v];
        if (c == NONE || (joined[v] && nodes.core_cluster(v) == NONE)) continue;
        emit(nodes.node_id[v], nodes.cluster_id[c]);
    }
    for (const auto& a : result.added)
        emit(nodes.node_id[a.node], nodes.cluster_id[a.cluster]);
}
