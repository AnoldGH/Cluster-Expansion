// Batched breadth-first search (BFS) inside one cluster.
//
// This is the only speed-critical part of the program. It knows nothing about files,
// clusterings or original node ids: the n members of the cluster are numbered 0..n-1.
// The terms used here are defined at the top of cluster_distances.hpp.
#pragma once
#include <vector>

#include "common/types.hpp"

// The edges with both ends inside the cluster.
// The neighbours of member v are adj[off[v]], ..., adj[off[v+1] - 1].
struct Subgraph {
    std::vector<u64> off;  // n + 1 positions in adj
    std::vector<u32> adj;  // every edge appears twice, once from each end
    u32 n() const { return u32(off.size() - 1); }
};

// How many members of the cluster are at each distance from one candidate:
//   hist[0]           members the candidate cannot reach
//   hist[d], d >= 1   members at distance d
using Hist = std::vector<u32>;

// The members adjacent to a candidate, in increasing order. Never empty.
// This is only a view: the numbers are stored by whoever created it.
struct AttachmentSet {
    const u32 *begin, *end;
    u32 size() const { return u32(end - begin); }
};

// The largest number of attachment sets that can be searched together.
constexpr u32 BATCH_SIZE = 512;

// Computes the distance histograms of up to BATCH_SIZE candidates with one shared search.
//
// Inputs:
//   cluster   the edges inside the cluster
//   sets      array of num_sets attachment sets, one per candidate
//   num_sets  how many sets to search together, 1 to BATCH_SIZE
// Output:
//   hists     array of num_sets histograms; hists[k] belongs to sets[k]
//
// Example: the cluster is the path 0-1-2 and sets[0] = {0}, meaning that candidate x is
// adjacent to member 0 only. Members 0, 1, 2 are at distance 1, 2, 3 from x, so
// hists[0] = {0, 1, 1, 1}.
void batched_bfs(const Subgraph& cluster, const AttachmentSet* sets, u32 num_sets, Hist* hists);

// Bytes of working memory that one batched_bfs call needs for a cluster of n members.
double bfs_state_bytes(u64 n);
