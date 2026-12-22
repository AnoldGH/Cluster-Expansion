#pragma once
#include <vector>
#include "common/types.hpp"

// Undirected compressed sparse row graph. A cluster uses the same layout
// as the whole graph, with its own local numbering from 0 to num_nodes()-1.
struct Graph {
    std::vector<u64> off{0};
    std::vector<u32> adj;

    u32 num_nodes() const { return u32(off.size() - 1); }
    u64 num_edges() const { return adj.size() / 2; }
    u64 degree(u32 v) const { return off[v + 1] - off[v]; }

    // A borrowed range, valid while the adjacency vector is unchanged.
    struct Neighbors {
        using Iterator = std::vector<u32>::const_iterator;
        Iterator first, last;
        Iterator begin() const { return first; }
        Iterator end() const { return last; }
    };

    Neighbors neighbors(u32 v) const {
        return {adj.begin() + off[v], adj.begin() + off[v + 1]};
    }
};
