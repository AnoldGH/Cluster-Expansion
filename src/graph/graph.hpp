// The network and the input clustering in memory.
//
// Original ids can be any integers. Inside the program, nodes are numbered 0, 1, 2, ... in
// increasing order of original id, and so are clusters. Example: with nodes 10, 35 and 700,
// node 35 has internal number 1. Original ids appear only when reading and writing files.
#pragma once
#include <vector>

#include "io/input.hpp"
#include "common/types.hpp"

// Everything known about the nodes and the input clustering, but not the edges.
struct NodeTable {
    u64 graph_hash = 0, clustering_hash = 0;  // identify the two input files
    std::vector<i64> node_id;      // original id of each node
    std::vector<i64> cluster_id;   // original id of each cluster
    std::vector<u32> raw_cluster;  // cluster of each node in the input file, or NONE
    std::vector<u32> cluster_size;  // number of members of each cluster

    // The cluster of node v, or NONE if v is unclustered. A node that is alone in its cluster
    // counts as unclustered; use raw_cluster to tell the difference.
    u32 core_cluster(u32 v) const {
        u32 c = raw_cluster[v];
        return (c == NONE || cluster_size[c] < 2) ? NONE : c;
    }
};

// The edges, without duplicates, directions or self-loops.
// The neighbours of node v are adj[off[v]], ..., adj[off[v+1] - 1], in increasing order.
struct Graph {
    std::vector<u64> off;  // one entry per node, plus one
    std::vector<u32> adj;  // every edge appears twice, once from each end
};

// Builds the internal network and clustering from the rows of the input files.
//
// Inputs:
//   edges       (source, target) rows; released here, to limit peak memory
//   membership  (node, cluster) rows
// Outputs:
//   nodes       filled in, except for the two hashes, which read_pairs provides
//   graph       filled in
//
// Nodes that appear in only one of the files are kept. Throws if a node is in more than one
// cluster.
void build(std::vector<IdPair>&& edges, const std::vector<IdPair>& membership, NodeTable& nodes,
           Graph& graph);
