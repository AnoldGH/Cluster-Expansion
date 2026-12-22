// Distances from every candidate node to one cluster.
#pragma once
#include <vector>

#include "bfs.hpp"
#include "graph.hpp"
#include "types.hpp"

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

ClusterResult process(const Context& cx, u32 c, int threads);
