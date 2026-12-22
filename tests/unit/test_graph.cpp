#include "graph/graph.hpp"
#include <cassert>

int main() {
    NodeTable nodes;
    Graph graph;
    build({{99, -5}, {-5, 99}, {10, 99}, {10, 10}}, {{100, 7}}, nodes, graph);
    assert(graph.num_nodes() == 4 && graph.num_edges() == 2);
    assert(graph.degree(2) == 2 && graph.degree(3) == 0);
    auto neighbors = graph.neighbors(2);
    assert(std::vector<u32>(neighbors.begin(), neighbors.end()) == std::vector<u32>({0, 1}));
    auto isolated = graph.neighbors(3);
    assert(isolated.begin() == isolated.end());
}
