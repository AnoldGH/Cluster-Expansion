// Distances from every candidate node to one cluster.
#pragma once
#include <vector>

#include "bfs.hpp"
#include "graph.hpp"
#include "scope.hpp"
#include "types.hpp"

struct ClusterIndex {
    const Graph& graph;
    std::vector<u32> cluster;     // cluster of each node, singletons excluded
    std::vector<u64> member_off;  // members of cluster c: members[member_off[c] ..)
    std::vector<u32> members;
    std::vector<u32> local;       // position of a node within its cluster
    ScopeSet scopes;

    Scope scope(u32 x) const {
        return cluster[x] == NONE ? Scope::Unclustered : Scope::Clustered;
    }
    u64 size(u32 c) const { return member_off[c + 1] - member_off[c]; }
    bool wanted(u32 x) const { return scopes.has(scope(x)); }
};

ClusterIndex make_cluster_index(const Graph& graph, const NodeTable& nodes, ScopeSet scopes);

struct ClusterResult {
    std::vector<u32> node;        // candidates, increasing
    std::vector<u32> hist_index;  // into hists
    std::vector<Hist> hists;
};

ClusterResult compute_cluster_distances(const ClusterIndex& index, u32 c, int threads);
