#include "assignment/selection.hpp"

namespace {
// A standard mixing function (SplitMix64): similar inputs give unrelated outputs.
u64 splitmix64(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// A pseudo-random number that depends only on the seed, the node and the cluster (original
// ids). Among tied clusters, the one with the smallest number wins, which gives each the
// same chance. The winner does not depend on B or on the order of processing.
//
// Changing this function changes which cluster wins a tie for a given seed.
u64 tie_break_hash(u64 seed, i64 node_id, i64 cluster_id) {
    return splitmix64(splitmix64(splitmix64(seed) ^ u64(node_id)) ^ u64(cluster_id));
}

// Candidates sharing a histogram pay for the statistic only once.
std::vector<double> summarize(const PairStats& stats, const Statistic& stat) {
    std::vector<double> distances(stats.histogram_count());
    for (size_t h = 0; h < distances.size(); ++h) {
        const auto view = stats.histogram(h);
        distances[h] = stat(view.bins, view.size);
    }
    return distances;
}

}  // namespace

void append_overlap(Selection& result, const PairStats& stats,
                    const Statistic& stat, double threshold) {
    const auto distances = summarize(stats, stat);
    stats.for_each_pair([&](u32 node, u32 cluster, u32 hist) {
        const double d = distances[hist];
        if (d <= threshold && d < INF) result.added.push_back({node, cluster, d});
    });
}

Selection select_disjoint(const NodeTable& nodes, const PairStats& stats,
                          const Statistic& stat, double threshold, u64 seed) {
    // The closest cluster found so far for one node.
    struct Best {
        double dist = INF;
        u64 hash = 0;        // tie_break_hash of that cluster
        u32 cluster = NONE;
        u32 num_closest = 0;  // how many clusters are at this distance
    };
    std::vector<Best> best(nodes.node_id.size());
    const auto dist = summarize(stats, stat);

    // Step 1: find the closest cluster of every node.
    stats.for_each_pair([&](u32 node, u32 cluster, u32 hist) {
        Best& closest = best[node];
        const double d = dist[hist];
        if (d == INF || d > closest.dist) return;
        const u64 hash = tie_break_hash(seed, nodes.node_id[node], nodes.cluster_id[cluster]);
        if (d < closest.dist) {
            closest = {d, hash, cluster, 1};
            return;
        }
        // A tie: the cluster with the smaller hash wins.
        closest.num_closest++;
        if (hash < closest.hash) {
            closest.hash = hash;
            closest.cluster = cluster;
        }
    });

    // Thresholding after tie-breaking keeps placements stable as B increases.
    Selection result;
    for (u32 node = 0; node < best.size(); node++)
        if (best[node].cluster != NONE && best[node].dist <= threshold) {
            result.added.push_back({node, best[node].cluster, best[node].dist});
            result.tied += best[node].num_closest > 1;
        }
    return result;
}
