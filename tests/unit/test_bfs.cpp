#include "bfs/bfs.hpp"

#include <algorithm>
#include <cassert>
#include <queue>
#include <random>

// One ordinary multi-source BFS, independent of the batched implementation.
Hist reference(const std::vector<std::vector<u32>>& edges, const std::vector<u32>& seeds) {
    std::vector<u32> distance(edges.size(), 0);
    std::queue<u32> queue;
    for (u32 v : seeds) {
        distance[v] = 1;
        queue.push(v);
    }
    while (!queue.empty()) {
        const auto u = queue.front();
        queue.pop();
        for (auto v : edges[u]) {
            if (distance[v]) continue;
            distance[v] = distance[u] + 1;
            queue.push(v);
        }
    }
    Hist result(1 + *std::max_element(distance.begin(), distance.end()));
    for (auto d : distance) ++result[d];
    return result;
}

void check(const std::vector<std::vector<u32>>& edges) {
    Graph graph;
    for (const auto& row : edges) {
        graph.adj.insert(graph.adj.end(), row.begin(), row.end());
        graph.off.push_back(graph.adj.size());
    }
    std::vector<std::vector<u32>> seeds(BATCH_SIZE);
    std::vector<AttachmentSet> sets;
    std::vector<Hist> expected;
    for (u32 k = 0; k < seeds.size(); ++k) {
        auto& row = seeds[k];
        row.push_back(k % edges.size());
        if (k % 3 == 1) row.push_back((k + 5) % edges.size());
        std::sort(row.begin(), row.end());
        sets.push_back({row.data(), row.data() + row.size()});
        expected.push_back(reference(edges, row));
    }
    for (u32 n : {1, 2, 63, 64, 65, 255, 256, 257, 511, 512}) {
        std::vector<Hist> result(n);
        batched_bfs(graph, sets.data(), n, result.data());
        assert(std::equal(result.begin(), result.end(), expected.begin()));
    }
}

// The three searches illustrated in docs/bfs.md.
void check_walkthrough() {
    Graph path{{0, 1, 3, 5, 7, 8}, {1, 0, 2, 1, 3, 2, 4, 3}};
    const u32 a[] = {0}, b[] = {1}, c[] = {0, 4};
    const AttachmentSet seeds[] = {{a, a + 1}, {b, b + 1}, {c, c + 2}};
    Hist result[3];
    batched_bfs(path, seeds, 3, result);
    assert(result[0] == Hist({0, 1, 1, 1, 1, 1}));
    assert(result[1] == Hist({0, 1, 2, 1, 1}));
    assert(result[2] == Hist({0, 2, 2, 1}));
}

int main() {
    check_walkthrough();
    // Disconnected path, isolates, duplicate ways to reach a member and wide frontiers.
    check({{1}, {0, 2}, {1, 3}, {2}, {}, {}, {}});
    std::vector<std::vector<u32>> edges(610);
    for (u32 i = 1; i < edges.size(); ++i) {
        edges[0].push_back(i);
        edges[i].push_back(0);
    }
    check(edges);
    std::mt19937 rng(72);
    for (u32 i = 1; i < edges.size(); ++i)
        for (u32 j = 1; j < i; ++j)
            if (rng() % 45 == 0) {
                edges[i].push_back(j);
                edges[j].push_back(i);
            }
    check(edges);
}
