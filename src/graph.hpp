// The network and its input clustering, with nodes and clusters relabelled from 0.
#pragma once
#include <vector>

#include "input.hpp"
#include "types.hpp"

// Nodes are relabelled 0..n-1 in increasing order of original id, clusters likewise.
struct NodeTable {
    u64 graph_hash = 0, clustering_hash = 0;
    std::vector<i64> node_id;      // original id of each node
    std::vector<i64> cluster_id;   // original id of each cluster
    std::vector<u32> raw_cluster;  // input cluster of each node, or NONE
    std::vector<u32> cluster_size;

    // Members of singleton clusters are treated as unclustered.
    u32 core_cluster(u32 v) const {
        u32 c = raw_cluster[v];
        return (c == NONE || cluster_size[c] < 2) ? NONE : c;
    }
};

struct Graph {
    std::vector<u64> off;  // neighbours of v are adj[off[v] .. off[v+1])
    std::vector<u32> adj;  // simple, undirected, sorted
};

// Throws if a node is in more than one cluster. Clustered nodes without edges are kept.
// Consumes `edges` to limit peak memory.
void build(std::vector<IdPair>&& edges, const std::vector<IdPair>& membership, NodeTable& nodes,
           Graph& graph);
