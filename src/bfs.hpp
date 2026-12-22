// Batched breadth-first search inside one cluster.
#pragma once
#include <vector>

#include "types.hpp"

struct LocalGraph {
    std::vector<u64> off;
    std::vector<u32> adj;
    u32 n() const { return u32(off.size() - 1); }
};

using Hist = std::vector<u32>;  // [unreachable, count at 1, count at 2, ...]

// sources[k] = [begin, end) of the k-th attachment set, in local node indices.
struct Range {
    const u32 *begin, *end;
};

constexpr u32 BATCH = 512;

void bfs_any(const LocalGraph& g, const Range* s, u32 count, Hist* out);
