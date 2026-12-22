// Distances from every candidate node to one cluster.
//
// A candidate of cluster C is a node outside C with a neighbour in C. Its attachment set S
// is the set of those neighbours. Candidates with the same S have the same distances to C.
#pragma once
#include <vector>

#include "bfs.hpp"
#include "graph.hpp"
#include "scope.hpp"
#include "types.hpp"

// The network organized by cluster. Holds a reference to the graph, which must outlive it.
struct ClusterIndex {
    const Graph& graph;
    std::vector<u32> cluster;     // cluster of each node, singletons excluded
    std::vector<u64> member_off;  // members of cluster c: members[member_off[c] ..)
    std::vector<u32> members;
    std::vector<u32> local;       // position of a node within its cluster
    ScopeSet scopes;              // which nodes may be candidates

    Scope scope(u32 x) const {
        return cluster[x] == NONE ? Scope::Unclustered : Scope::Clustered;
    }
    u64 size(u32 c) const { return member_off[c + 1] - member_off[c]; }
    bool wanted(u32 x) const { return scopes.has(scope(x)); }
};

ClusterIndex make_cluster_index(const Graph& graph, const NodeTable& nodes, ScopeSet scopes);

// Candidate node[j] has the histogram hists[hist_index[j]].
struct ClusterResult {
    std::vector<u32> node;        // candidates, increasing
    std::vector<u32> hist_index;  // into hists
    std::vector<Hist> hists;
};

// All candidates of cluster c; empty if there are none. Uses `threads` threads. Safe to call
// for different clusters at the same time with threads = 1. The result does not depend on
// the thread count.
ClusterResult compute_cluster_distances(const ClusterIndex& index, u32 c, int threads);
