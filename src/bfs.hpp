// Batched breadth-first search inside one cluster.
#pragma once
#include <vector>

#include "types.hpp"

struct Subgraph {
    std::vector<u64> off;
    std::vector<u32> adj;
    u32 n() const { return u32(off.size() - 1); }
};

using Hist = std::vector<u32>;  // [unreachable, count at 1, count at 2, ...]

// Members of C adjacent to a candidate, as local indices.
struct AttachmentSet {
    const u32 *begin, *end;
    u32 size() const { return u32(end - begin); }
};

constexpr u32 BATCH_SIZE = 512;

void batched_bfs(const Subgraph& g, const AttachmentSet* s, u32 count, Hist* out);

// Working memory of one batched_bfs call on a cluster of n members.
double bfs_state_bytes(u64 n);
