#include "cluster_distances.hpp"

#include <algorithm>
#include <cstdio>
#include <numeric>

#include "parallel_sort.hpp"

// Counting sort of the nodes by cluster; members stay in increasing node order.
ClusterIndex make_cluster_index(const Graph& graph, const NodeTable& nodes, ScopeSet scopes) {
    const u32 n = u32(nodes.node_id.size()), k = u32(nodes.cluster_id.size());
    ClusterIndex index{graph, {}, {}, {}, {}, scopes};
    index.cluster.resize(n);
    index.local.assign(n, 0);
    index.member_off.assign(k + 1, 0);
    for (u32 v = 0; v < n; v++) {
        index.cluster[v] = nodes.core_cluster(v);
        if (index.cluster[v] != NONE) index.member_off[index.cluster[v] + 1]++;
    }
    for (u32 c = 0; c < k; c++) index.member_off[c + 1] += index.member_off[c];

    index.members.resize(index.member_off[k]);
    std::vector<u64> pos(index.member_off.begin(), index.member_off.end() - 1);
    for (u32 v = 0; v < n; v++) {
        const u32 c = index.cluster[v];
        if (c == NONE) continue;
        index.local[v] = u32(pos[c] - index.member_off[c]);
        index.members[pos[c]++] = v;
    }
    return index;
}

namespace {

constexpr double PROGRESS_SECONDS = 10;

// G[C] and the edges leaving C towards wanted candidates.
struct ExtractedCluster {
    Subgraph subgraph;
    std::vector<u64> boundary;  // (candidate << 32) | local member, one per crossing edge
};

ExtractedCluster extract_cluster(const ClusterIndex& index, u32 c) {
    const Graph& graph = index.graph;
    const u32* members = index.members.data() + index.member_off[c];
    const u32 n = u32(index.size(c));
    ExtractedCluster out;
    out.subgraph.off.assign(n + 1, 0);
    for (u32 i = 0; i < n; i++) {
        const u32 v = members[i];
        for (u64 e = graph.off[v]; e < graph.off[v + 1]; e++) {
            const u32 x = graph.adj[e];
            if (index.cluster[x] == c)
                out.subgraph.adj.push_back(index.local[x]);
            else if (index.wanted(x))
                out.boundary.push_back(u64(x) << 32 | i);
        }
        out.subgraph.off[i + 1] = out.subgraph.adj.size();
    }
    return out;
}

// Candidates grouped by attachment set.
struct CandidateGroups {
    std::vector<u32> node;                // candidates, increasing
    std::vector<u32> group;               // index into distinct, for each candidate
    std::vector<AttachmentSet> distinct;  // point into attach
    std::vector<u32> attach;

    CandidateGroups() = default;
    CandidateGroups(CandidateGroups&&) = default;  // moving keeps the pointers valid
    CandidateGroups(const CandidateGroups&) = delete;
};

// Expects at least one boundary edge, and frees `boundary` when done with it.
CandidateGroups group_by_attachment(std::vector<u64>&& boundary, int threads) {
    CandidateGroups out;
    par_sort(boundary.begin(), boundary.end(), threads);

    // Attachment set of candidate j is attach[start[j] .. start[j+1]).
    out.attach.resize(boundary.size());
    std::vector<u64> start;
    for (size_t i = 0; i < boundary.size(); i++) {
        const u32 x = u32(boundary[i] >> 32);
        if (out.node.empty() || out.node.back() != x) {
            out.node.push_back(x);
            start.push_back(i);
        }
        out.attach[i] = u32(boundary[i]);
    }
    start.push_back(boundary.size());
    std::vector<u64>().swap(boundary);

    // Lexicographic order puts equal sets together, and sets sharing a first member
    // close to each other, so that batches have overlapping frontiers.
    auto set_of = [&](u32 j) {
        return AttachmentSet{out.attach.data() + start[j], out.attach.data() + start[j + 1]};
    };
    auto less = [&](u32 a, u32 b) {
        AttachmentSet p = set_of(a), q = set_of(b);
        return std::lexicographical_compare(p.begin, p.end, q.begin, q.end);
    };
    std::vector<u32> order(out.node.size());
    std::iota(order.begin(), order.end(), 0u);
    par_sort(order.begin(), order.end(), less, threads);

    out.group.resize(order.size());
    for (u32 j : order) {
        AttachmentSet p = set_of(j);
        if (out.distinct.empty() || !std::equal(p.begin, p.end, out.distinct.back().begin,
                                                out.distinct.back().end))
            out.distinct.push_back(p);
        out.group[j] = u32(out.distinct.size() - 1);
    }
    return out;
}

// One histogram per attachment set, BATCH_SIZE sets at a time. Neighbouring sets share a batch.
std::vector<Hist> run_batches(const Subgraph& subgraph, const std::vector<AttachmentSet>& sets,
                              int threads) {
    std::vector<Hist> hists(sets.size());
    const i64 batches = i64((sets.size() + BATCH_SIZE - 1) / BATCH_SIZE);
    const double began = now_seconds();
    double last = began;
    i64 done = 0;
#pragma omp parallel for schedule(dynamic) num_threads(threads) if (threads > 1)
    for (i64 b = 0; b < batches; b++) {
        const size_t lo = size_t(b) * BATCH_SIZE;
        const u32 count = u32(std::min<size_t>(BATCH_SIZE, sets.size() - lo));
        batched_bfs(subgraph, &sets[lo], count, &hists[lo]);
        if (threads > 1) {
#pragma omp critical(progress)
            {
                done++;
                if (now_seconds() - last > PROGRESS_SECONDS) {
                    last = now_seconds();
                    fprintf(stderr, "  cluster of %u nodes: %ld of %ld batches after %.0fs\n",
                            subgraph.n(), long(done), long(batches), last - began);
                }
            }
        }
    }
    return hists;
}

}  // namespace

ClusterResult compute_cluster_distances(const ClusterIndex& index, u32 c, int threads) {
    ExtractedCluster cluster = extract_cluster(index, c);
    if (cluster.boundary.empty()) return {};
    CandidateGroups groups = group_by_attachment(std::move(cluster.boundary), threads);
    std::vector<Hist> hists = run_batches(cluster.subgraph, groups.distinct, threads);
    return {std::move(groups.node), std::move(groups.group), std::move(hists)};
}
