#include "bfs/traversal.hpp"
#include <algorithm>
#include <cassert>
#include <random>

// Compare every layer, including the frontier indices and previously seen members.
template <std::size_t Width>
void check(const Graph& graph, u32 count) {
    bfs::State<Width> state(graph.num_nodes());
    for (u32 k = 0; k < count; ++k) state.seed(k % 47, k);
    for (u32 round = 0; !state.frontier.empty(); ++round) {
        assert(round < graph.num_nodes());
        auto pull = state;
        bfs::push_step(graph, state);
        bfs::pull_step(graph, pull);
        assert(state.next == pull.next);
        std::sort(state.next_frontier.begin(), state.next_frontier.end());
        assert(state.next_frontier == pull.next_frontier);
        for (u32 v = 0; v < graph.num_nodes(); ++v)
            assert((state.next[v] & state.visited[v]).none());
        state.advance_frontier();
        for (u32 v = 0; v < graph.num_nodes(); ++v) {
            assert(state.next[v].none());
            assert((state.current[v] & ~state.visited[v]).none());
        }
    }
}

int main() {
    Graph graph;
    std::mt19937 rng(23);
    std::vector<std::vector<u32>> rows(120);
    for (u32 v = 1; v < rows.size(); ++v) {
        for (u32 u = 0; u < v; ++u) {
            if (rng() % 6 != 0) continue;
            rows[v].push_back(u);
            rows[u].push_back(v);
        }
    }
    for (const auto& row : rows) {
        graph.adj.insert(graph.adj.end(), row.begin(), row.end());
        graph.off.push_back(graph.adj.size());
    }
    check<64>(graph, 1);
    check<64>(graph, 64);
    check<256>(graph, 65);
    check<512>(graph, 257);
    check<512>(graph, 512);
}
