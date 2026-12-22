#pragma once
#include "bfs/bfs_state.hpp"
#include "graph/csr.hpp"

namespace bfs {

// Push each search from its current frontier to unvisited neighbors.
// Several parents can reach the same vertex in one round. List that vertex once.
template <std::size_t Width>
void push_step(const Graph& graph, State<Width>& state) {
    for (u32 u : state.frontier) {
        for (u32 v : graph.neighbors(u)) {
            const auto discovered = state.current[u] & ~state.visited[v];
            if (discovered.none()) continue;
            if (state.next[v].none()) state.next_frontier.push_back(v);
            state.next[v] |= discovered;
        }
    }
}

// Pull from the same frontier, stopping once all missing searches have arrived.
template <std::size_t Width>
void pull_step(const Graph& graph, State<Width>& state) {
    for (u32 v = 0; v < graph.num_nodes(); ++v) {
        const auto missing = state.searches & ~state.visited[v];
        if (missing.none()) continue;

        typename State<Width>::Mask discovered;
        unsigned scanned = 0;
        for (u32 u : graph.neighbors(v)) {
            discovered |= state.current[u];
            // Amortize the mask comparison across several neighbor visits.
            if (++scanned % 8 == 0 && (missing & ~discovered).none()) break;
        }
        discovered &= missing;
        if (discovered.none()) continue;
        state.next[v] = discovered;
        state.next_frontier.push_back(v);
    }
}

template <std::size_t Width>
void discover_next_frontier(const Graph& graph, State<Width>& state) {
    // Pull when the frontier accounts for over a quarter of all adjacency entries.
    u64 frontier_degree = 0;
    for (u32 v : state.frontier) frontier_degree += graph.degree(v);
    if (frontier_degree > 2 * graph.num_edges() / 4)
        pull_step(graph, state);
    else
        push_step(graph, state);
}

}  // namespace bfs
