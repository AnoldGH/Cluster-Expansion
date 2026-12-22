// Batched breadth-first search inside one cluster.
//
// This is the only speed-critical part of the program. It knows nothing about files,
// clusterings or original ids: members of the cluster are numbered 0..n-1.
#pragma once
#include <vector>

#include "types.hpp"

// G[C]: only the edges with both ends in C. Neighbours of v are adj[off[v] .. off[v+1]).
struct Subgraph {
    std::vector<u64> off;
    std::vector<u32> adj;
    u32 n() const { return u32(off.size() - 1); }
};

using Hist = std::vector<u32>;  // [unreachable, count at 1, count at 2, ...]

// Members of C adjacent to a candidate, as increasing local indices. Never empty.
// Points into memory owned by the caller.
struct AttachmentSet {
    const u32 *begin, *end;
    u32 size() const { return u32(end - begin); }
};

constexpr u32 BATCH_SIZE = 512;

// Fills out[k] with the distance histogram of a candidate attached to sources[k], for
// k < count <= BATCH_SIZE. Distances are from the candidate, so the attachment set itself
// is at distance 1.
void batched_bfs(const Subgraph& g, const AttachmentSet* s, u32 count, Hist* out);

// Working memory of one batched_bfs call on a cluster of n members.
double bfs_state_bytes(u64 n);
