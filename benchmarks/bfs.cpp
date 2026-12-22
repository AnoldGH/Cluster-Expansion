// Time just the batched search. Graph construction and file I/O are excluded.
#include "bfs/bfs.hpp"
#include <algorithm>
#include <cstdio>
#include <random>

Graph make_graph(u32 n, int links) {
    std::mt19937 rng(137);
    std::vector<std::vector<u32>> rows(n);
    for (u32 v = 1; v < n; ++v) {
        // The first edge forms a path. Extra edges connect to earlier vertices.
        for (int k = 0; k < links; ++k) {
            u32 u = k == 0 ? v - 1 : rng() % v;
            rows[v].push_back(u);
            rows[u].push_back(v);
        }
    }
    Graph graph;
    for (auto& row : rows) {
        std::sort(row.begin(), row.end());
        row.erase(std::unique(row.begin(), row.end()), row.end());
        graph.adj.insert(graph.adj.end(), row.begin(), row.end());
        graph.off.push_back(graph.adj.size());
    }
    return graph;
}

void measure(const char* name, const Graph& graph) {
    u32 sources[BATCH_SIZE];
    AttachmentSet sets[BATCH_SIZE];
    Hist histograms[BATCH_SIZE];
    for (u32 k = 0; k < BATCH_SIZE; ++k) {
        sources[k] = k;
        sets[k] = {sources + k, sources + k + 1};
    }
    for (int count : {64, 256, 512}) {
        std::vector<double> times;
        for (int repeat = 0; repeat < 9; ++repeat) {
            double start = now_seconds();
            batched_bfs(graph, sets, count, histograms);
            times.push_back(now_seconds() - start);
        }
        std::sort(times.begin(), times.end());
        std::printf("%-12s %3d searches   %7.3f ms\n", name, count, times[4] * 1000);
    }
}

int main() {
    measure("sparse", make_graph(12000, 5));
    measure("path", make_graph(900, 1));
    measure("high degree", make_graph(12000, 80));
}
