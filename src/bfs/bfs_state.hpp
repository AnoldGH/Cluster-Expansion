#pragma once
#include <bitset>
#include <vector>
#include "common/types.hpp"

namespace bfs {

// At distance d, current[v][k] means search k first reached member v at d.
// visited includes all distances through d. next starts empty for distance d+1.
// Each frontier lists exactly the members with a nonempty corresponding mask.
template <std::size_t Width>
struct State {
    using Mask = std::bitset<Width>;
    std::vector<Mask> visited, current, next;
    std::vector<u32> frontier, next_frontier;
    Mask searches;  // excludes unused bits in a partially filled batch

    explicit State(u32 n) : visited(n), current(n), next(n) {}

    void seed(u32 member, u32 search) {
        searches.set(search);
        if (current[member].none()) frontier.push_back(member);
        current[member].set(search);
        visited[member].set(search);
    }

    void advance_frontier() {
        for (u32 v : next_frontier) visited[v] |= next[v];
        // Reuse the cleared masks as next-round scratch space.
        for (u32 v : frontier) current[v].reset();
        current.swap(next);
        frontier.swap(next_frontier);
        next_frontier.clear();
    }
};

}  // namespace bfs
