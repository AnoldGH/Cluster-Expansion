#include "cluster_distances.hpp"

#include <algorithm>
#include <cstdio>
#include <numeric>

#include "parallel_sort.hpp"

ClusterResult compute_cluster_distances(const ClusterIndex& index, u32 c, int threads) {
    const u32* members = index.members.data() + index.member_off[c];
    const u32 n = u32(index.member_off[c + 1] - index.member_off[c]);

    Subgraph subgraph;
    subgraph.off.assign(n + 1, 0);
    std::vector<u64> boundary;  // (candidate << 32) | local member
    for (u32 i = 0; i < n; i++) {
        const u32 v = members[i];
        for (u64 e = index.graph.off[v]; e < index.graph.off[v + 1]; e++) {
            const u32 x = index.graph.adj[e];
            if (index.cluster[x] == c)
                subgraph.adj.push_back(index.local[x]);
            else if (index.wanted(x))
                boundary.push_back(u64(x) << 32 | i);
        }
        subgraph.off[i + 1] = subgraph.adj.size();
    }

    ClusterResult r;
    if (boundary.empty()) return r;
    par_sort(boundary.begin(), boundary.end(), threads);

    // Attachment set of candidate j is attach[start[j] .. start[j+1]).
    std::vector<u32> attach(boundary.size());
    std::vector<u64> start;
    for (size_t i = 0; i < boundary.size(); i++) {
        const u32 x = u32(boundary[i] >> 32);
        if (r.node.empty() || r.node.back() != x) {
            r.node.push_back(x);
            start.push_back(i);
        }
        attach[i] = u32(boundary[i]);
    }
    start.push_back(boundary.size());
    std::vector<u64>().swap(boundary);

    // Lexicographic order puts equal sets together, and sets sharing a first member
    // close to each other, so that batches have overlapping frontiers.
    auto range = [&](u32 j) {
        return AttachmentSet{&attach[start[j]], attach.data() + start[j + 1]};
    };
    std::vector<u32> order(r.node.size());
    std::iota(order.begin(), order.end(), 0u);

    auto less = [&](u32 a, u32 b) {
        AttachmentSet p = range(a), q = range(b);
        return std::lexicographical_compare(p.begin, p.end, q.begin, q.end);
    };
    par_sort(order.begin(), order.end(), less, threads);

    std::vector<AttachmentSet> distinct;
    r.hist_index.resize(order.size());
    for (u32 j : order) {
        AttachmentSet p = range(j);
        if (distinct.empty() ||
            !std::equal(p.begin, p.end, distinct.back().begin, distinct.back().end))
            distinct.push_back(p);
        r.hist_index[j] = u32(distinct.size() - 1);
    }

    r.hists.resize(distinct.size());
    const i64 batches = i64((distinct.size() + BATCH_SIZE - 1) / BATCH_SIZE);
    const double began = now_seconds();
    double last = began;
    i64 done = 0;
#pragma omp parallel for schedule(dynamic) num_threads(threads) if (threads > 1)
    for (i64 b = 0; b < batches; b++) {
        const size_t lo = size_t(b) * BATCH_SIZE;
        const u32 count = u32(std::min<size_t>(BATCH_SIZE, distinct.size() - lo));
        batched_bfs(subgraph, &distinct[lo], count, &r.hists[lo]);
        if (threads > 1) {
#pragma omp critical(progress)
            {
                done++;
                if (now_seconds() - last > 10) {
                    last = now_seconds();
                    fprintf(stderr, "  cluster of %u nodes: %ld of %ld batches after %.0fs\n", n,
                            long(done), long(batches), last - began);
                }
            }
        }
    }
    return r;
}
