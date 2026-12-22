// Stage 1 for one cluster. compute_cluster_distances, at the end of the file, runs:
//   extract_cluster      cut the cluster and its boundary edges out of the network
//   group_by_attachment  find the candidates and their distinct attachment sets
//   run_batches          search from each distinct set
// See cluster_distances.hpp for the vocabulary.
#include "distance/cluster_distances.hpp"

#include <algorithm>
#include <cstdio>
#include <numeric>

#include "common/parallel_sort.hpp"

ClusterIndex make_cluster_index(const Graph& graph, const NodeTable& nodes, ScopeSet scopes) {
    const u32 num_nodes = u32(nodes.node_id.size());
    const u32 num_clusters = u32(nodes.cluster_id.size());
    ClusterIndex index{graph, {}, {}, {}, {}, scopes};
    index.cluster.resize(num_nodes);
    index.local.assign(num_nodes, 0);
    index.member_off.assign(num_clusters + 1, 0);

    // Step 1: count the members of each cluster c in member_off[c + 1], then add up the
    // counts so that member_off[c] is where cluster c starts.
    for (u32 v = 0; v < num_nodes; v++) {
        index.cluster[v] = nodes.core_cluster(v);
        if (index.cluster[v] != NONE) index.member_off[index.cluster[v] + 1]++;
    }
    for (u32 c = 0; c < num_clusters; c++) index.member_off[c + 1] += index.member_off[c];

    // Step 2: put each node into the next free place of its cluster.
    index.members.resize(index.member_off[num_clusters]);
    std::vector<u64> next_free(index.member_off.begin(), index.member_off.end() - 1);
    for (u32 v = 0; v < num_nodes; v++) {
        const u32 c = index.cluster[v];
        if (c == NONE) continue;
        index.local[v] = u32(next_free[c] - index.member_off[c]);
        index.members[next_free[c]++] = v;
    }
    return index;
}

namespace {

// How often run_batches reports progress on a very large cluster.
constexpr double PROGRESS_SECONDS = 10;

// One cluster cut out of the network.
struct ExtractedCluster {
    Subgraph subgraph;  // edges between members, in local numbers
    // One number per boundary edge, holding both ends: the candidate in the upper 32 bits
    // and the member's local number in the lower 32. Sorting these numbers therefore sorts
    // by candidate first, then by member.
    std::vector<u64> boundary;
};

// Visits every edge of every member of cluster c, and sorts it into one of three kinds:
//   other end is in c             -> subgraph
//   other end may be a candidate  -> boundary
//   otherwise                     -> ignored (that kind of node is not wanted in this run)
//
// Only edges with both ends in c enter the subgraph. This is what restricts all paths to
// the inside of the cluster.
ExtractedCluster extract_cluster(const ClusterIndex& index, u32 c) {
    const Graph& graph = index.graph;
    const u32* members = index.members.data() + index.member_off[c];
    const u32 num_members = u32(index.size(c));
    ExtractedCluster out;
    out.subgraph.off.assign(num_members + 1, 0);
    for (u32 i = 0; i < num_members; i++) {
        const u32 member = members[i];
        for (u64 e = graph.off[member]; e < graph.off[member + 1]; e++) {
            const u32 neighbour = graph.adj[e];
            if (index.cluster[neighbour] == c)
                out.subgraph.adj.push_back(index.local[neighbour]);
            else if (index.wanted(neighbour))
                out.boundary.push_back(u64(neighbour) << 32 | i);
        }
        out.subgraph.off[i + 1] = out.subgraph.adj.size();
    }
    return out;
}

// The candidates of one cluster, grouped by attachment set.
// The attachment set of candidate node[j] is distinct[group[j]].
struct CandidateGroups {
    std::vector<u32> node;                // the candidates, in increasing order
    std::vector<u32> group;               // one entry per candidate
    std::vector<AttachmentSet> distinct;  // the different attachment sets
    std::vector<u32> attach;              // the numbers that `distinct` points to

    // Copying would leave `distinct` pointing into the original, so only moving is allowed.
    CandidateGroups() = default;
    CandidateGroups(CandidateGroups&&) = default;
    CandidateGroups(const CandidateGroups&) = delete;
};

// Finds the candidates, and which of them share an attachment set.
//
// `boundary` holds the boundary edges as described in ExtractedCluster. It must not be
// empty, and its memory is released here because it can be large.
//
// Example: candidates 7, 8 and 9 have attachment sets {0}, {0, 2} and {0}. Then
//   node = {7, 8, 9}, distinct = {{0}, {0, 2}}, group = {0, 1, 0}.
CandidateGroups group_by_attachment(std::vector<u64>&& boundary, int threads) {
    CandidateGroups out;

    // Step 1: sort the edges, so that those of the same candidate are next to each other.
    par_sort(boundary.begin(), boundary.end(), threads);

    // Step 2: split them by candidate. The attachment set of candidate j is then
    // attach[start[j]], ..., attach[start[j+1] - 1].
    out.attach.resize(boundary.size());
    std::vector<u64> start;
    for (size_t i = 0; i < boundary.size(); i++) {
        const u32 candidate = u32(boundary[i] >> 32);
        if (out.node.empty() || out.node.back() != candidate) {
            out.node.push_back(candidate);
            start.push_back(i);
        }
        out.attach[i] = u32(boundary[i]);  // keeps the lower 32 bits: the member
    }
    start.push_back(boundary.size());
    std::vector<u64>().swap(boundary);  // releases the memory

    // Step 3: order the candidates by attachment set, compared like words in a dictionary.
    // Equal sets become neighbours. Sets that begin with the same member also end up close
    // together, so a batch tends to search the same part of the cluster.
    auto set_of = [&](u32 j) {
        return AttachmentSet{out.attach.data() + start[j], out.attach.data() + start[j + 1]};
    };
    auto set_less = [&](u32 j1, u32 j2) {
        AttachmentSet a = set_of(j1), b = set_of(j2);
        return std::lexicographical_compare(a.begin, a.end, b.begin, b.end);
    };
    std::vector<u32> order(out.node.size());
    std::iota(order.begin(), order.end(), 0u);  // 0, 1, 2, ...
    par_sort(order.begin(), order.end(), set_less, threads);

    // Step 4: start a new group whenever the set differs from the previous one.
    out.group.resize(order.size());
    for (u32 j : order) {
        AttachmentSet set = set_of(j);
        if (out.distinct.empty() || !std::equal(set.begin, set.end, out.distinct.back().begin,
                                                out.distinct.back().end))
            out.distinct.push_back(set);
        out.group[j] = u32(out.distinct.size() - 1);
    }
    return out;
}

// Computes the histogram of every attachment set, BATCH_SIZE sets at a time.
//
// Inputs:
//   subgraph  the edges inside the cluster
//   sets      the distinct attachment sets
//   threads   how many batches to run at the same time
// Returns one histogram per set, in the same order.
//
// Example: 1300 sets are searched in three batches of 512, 512 and 276.
std::vector<Hist> run_batches(const Subgraph& subgraph, const std::vector<AttachmentSet>& sets,
                              int threads, bool progress) {
    std::vector<Hist> hists(sets.size());
    const i64 num_batches = i64((sets.size() + BATCH_SIZE - 1) / BATCH_SIZE);  // rounded up
    const double began = now_seconds();
    double last_report = began;
    i64 batches_done = 0;
#pragma omp parallel for schedule(dynamic) num_threads(threads) if (threads > 1)
    for (i64 b = 0; b < num_batches; b++) {
        const size_t first = size_t(b) * BATCH_SIZE;
        const u32 num_sets = u32(std::min<size_t>(BATCH_SIZE, sets.size() - first));
        batched_bfs(subgraph, &sets[first], num_sets, &hists[first]);

        // Only very large clusters run with several threads, and only those need progress.
        if (progress && threads > 1) {
#pragma omp critical(progress)
            {
                batches_done++;
                if (now_seconds() - last_report > PROGRESS_SECONDS) {
                    last_report = now_seconds();
                    fprintf(stderr, "  cluster of %u nodes: %ld of %ld batches after %.0fs\n",
                            subgraph.n(), long(batches_done), long(num_batches),
                            last_report - began);
                }
            }
        }
    }
    return hists;
}

}  // namespace

ClusterResult compute_cluster_distances(const ClusterIndex& index, u32 c, int threads, bool progress) {
    ExtractedCluster cluster = extract_cluster(index, c);
    if (cluster.boundary.empty()) return {};
    CandidateGroups groups = group_by_attachment(std::move(cluster.boundary), threads);
    std::vector<Hist> hists = run_batches(cluster.subgraph, groups.distinct, threads, progress);
    return {std::move(groups.node), std::move(groups.group), std::move(hists)};
}
