#include "distance/distance.hpp"
#include <omp.h>
#include <algorithm>
#include <cstdio>
#include <numeric>
#include "distance/cluster_distances.hpp"

namespace {

// A cluster counts as "big" (see Schedule) if its estimated cost is more than MIN_BIG_COST
// and also more than 1/BIG_SHARE of what each thread would get in an even split of the
// total. These affect speed only, not results.
constexpr double MIN_BIG_COST = 1e6;
constexpr double BIG_SHARE = 4;

// Combines the results of all clusters into the form that is saved to disk, keeping only
// the candidates of one scope.
//
// Inputs:
//   index    used to look up the scope of each candidate
//   results  results[c] holds the distances to cluster c, for candidates of any scope
//   scope    which candidates to keep
//
// Histograms are renumbered, because each cluster numbers its own from 0 and some are not
// used by the chosen scope. Example: cluster 0 has 3 histograms, of which only 0 and 2
// belong to unclustered candidates. In the unclustered output they become 0 and 1, and the
// histograms of cluster 1 continue from 2.
PairStats collect(const ClusterIndex& index, const std::vector<ClusterResult>& results,
                  Scope scope) {
    PairStats stats;
    stats.cluster_off.push_back(0);
    stats.hist_off.push_back(0);
    std::vector<u32> new_index;  // new number of each histogram of this cluster, or NONE
    for (const ClusterResult& result : results) {
        new_index.assign(result.hists.size(), NONE);
        for (size_t j = 0; j < result.node.size(); j++) {
            if (index.scope(result.node[j]) != scope) continue;
            u32& hist_index = new_index[result.hist_index[j]];
            if (hist_index == NONE) {
                // First use of this histogram: append it and give it the next number.
                if (stats.hist_off.size() > NONE) throw Error("too many distinct histograms");
                hist_index = u32(stats.hist_off.size() - 1);
                const Hist& hist = result.hists[result.hist_index[j]];
                stats.hist.insert(stats.hist.end(), hist.begin(), hist.end());
                stats.hist_off.push_back(stats.hist.size());
            }
            stats.node.push_back(result.node[j]);
            stats.hist_index.push_back(hist_index);
        }
        stats.cluster_off.push_back(stats.node.size());
    }
    return stats;
}

// (Heuristic) Estimates how long each cluster will take, in arbitrary units. Used only to
// plan the order of the work.
//
//   cost = number of batches * size of the cluster (members + edges inside)
//
// The number of batches is estimated from the boundary edges, since the number of distinct
// attachment sets is not known yet. Clusters without candidates have cost 0.
std::vector<double> estimate_costs(const ClusterIndex& index) {
    const Graph& graph = index.graph;
    const u32 num_clusters = u32(index.member_off.size() - 1);
    std::vector<double> cost(num_clusters, 0);
#pragma omp parallel for schedule(dynamic, 64)
    for (u32 c = 0; c < num_clusters; c++) {
        u64 edges_inside = 0, boundary_edges = 0;
        for (u64 i = index.member_off[c]; i < index.member_off[c + 1]; i++) {
            const u32 member = index.members[i];
            for (u64 e = graph.off[member]; e < graph.off[member + 1]; e++) {
                const u32 neighbour = graph.adj[e];
                if (index.cluster[neighbour] == c)
                    edges_inside++;
                else if (index.wanted(neighbour))
                    boundary_edges++;
            }
        }
        if (boundary_edges)
            cost[c] = (double(boundary_edges) / BATCH_SIZE + 1) *
                      double(edges_inside + index.size(c));
    }
    return cost;
}

// The clusters that have candidates, split by how they should be run.
struct Schedule {
    std::vector<u32> big;    // run one at a time, using several threads for its batches
    std::vector<u32> small;  // run many at the same time, one thread each; costliest first
};

// Decides how to run each cluster.
//
// Running many clusters at once with one thread each is the most efficient, but does not
// suit very large clusters, for two reasons:
//   - time:   one thread would still be working on it long after the others have finished
//   - memory: each thread needs working memory proportional to the size of its cluster
// Clusters with either problem go into `big`.
//
// memory_budget is in bytes and covers the working memory of the search only.
Schedule make_schedule(const ClusterIndex& index, int threads, double memory_budget) {
    const std::vector<double> cost = estimate_costs(index);
    const double total_cost = std::accumulate(cost.begin(), cost.end(), 0.0);
    Schedule out;
    for (u32 c = 0; c < cost.size(); c++) {
        if (cost[c] == 0) continue;
        const bool takes_too_long =
            cost[c] > MIN_BIG_COST && cost[c] > total_cost / (BIG_SHARE * threads);
        const bool needs_too_much_memory =
            bfs_state_bytes(index.size(c)) * threads > memory_budget;
        const bool is_big = threads > 1 && (takes_too_long || needs_too_much_memory);
        (is_big ? out.big : out.small).push_back(c);
    }
    // Starting with the costliest avoids being left with a long one at the end.
    std::sort(out.small.begin(), out.small.end(), [&](u32 c1, u32 c2) {
        return cost[c1] != cost[c2] ? cost[c1] > cost[c2] : c1 < c2;
    });
    return out;
}

// Computes the distances for all clusters.
//
// Inputs:
//   index    the network organized by cluster
//   nodes    used only to print original cluster ids
//   threads  number of threads to use in total
//   mem_gb   the --mem-gb option: limit on the search's working memory
// Returns one result per cluster; it is empty for clusters without candidates.
std::vector<ClusterResult> compute_all(const ClusterIndex& index, const NodeTable& nodes,
                                       int threads, double mem_gb, bool progress) {
    const double memory_budget = mem_gb * 1e9;
    const Schedule schedule = make_schedule(index, threads, memory_budget);
    const std::vector<u32>&big = schedule.big, &small = schedule.small;
    const double began = now_seconds();
    std::vector<ClusterResult> results(nodes.cluster_id.size());

    // Big clusters: one at a time, with as many threads as fit in the memory budget.
    for (u32 c : big) {
        const double threads_that_fit = memory_budget / bfs_state_bytes(index.size(c));
        const int threads_used = std::max(1, int(std::min(double(threads), threads_that_fit)));
        if (progress && threads_used < threads)
            fprintf(stderr, "cluster %ld: %d of %d threads fit in --mem-gb %g\n",
                    long(nodes.cluster_id[c]), threads_used, threads, mem_gb);
        results[c] = compute_cluster_distances(index, c, threads_used, progress);
    }

    // Small clusters: many at the same time, with one thread each.
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < small.size(); i++)
        results[small[i]] = compute_cluster_distances(index, small[i], 1, false);

    if (progress)
        fprintf(stderr, "distances for %zu clusters (%zu run with parallel batches) in %.1fs\n",
                big.size() + small.size(), big.size(), now_seconds() - began);
    return results;
}

}  // namespace

void compute_distances(const Graph& graph, const NodeTable& nodes, ScopeSet scopes,
                       double mem_gb, const ReceivePairs& receive, bool progress) {
    if (!(mem_gb > 0)) throw Error("BFS memory budget must be positive");
    const ClusterIndex index = make_cluster_index(graph, nodes, scopes);
    const auto results = compute_all(index, nodes, omp_get_max_threads(), mem_gb, progress);
    for (Scope scope : ALL_SCOPES)
        if (scopes.has(scope)) receive(scope, collect(index, results, scope));
}
