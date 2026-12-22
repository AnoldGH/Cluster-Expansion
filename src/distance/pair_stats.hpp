#pragma once
#include <vector>
#include "common/types.hpp"

// A borrowed slice. Bin zero counts unreachable members.
struct HistogramView {
    const u32* bins;
    size_t size;
};

// The distance histograms of all (candidate, cluster) pairs of one scope.
//
// Pairs are stored cluster by cluster. Pair i consists of candidate node[i], the cluster c
// with cluster_off[c] <= i < cluster_off[c+1], and histogram number hist_index[i].
//
// Histogram number h is hist[hist_off[h]], ..., hist[hist_off[h+1] - 1]. Its first value is
// the number of unreachable members, and the following ones are the numbers of members at
// distance 1, 2, and so on. Several pairs can share a histogram.
//
// Example: nodes 7 and 8 are candidates of cluster 0, node 7 also of cluster 1.
//   cluster_off = {0, 2, 3}     pairs 0 and 1 belong to cluster 0, pair 2 to cluster 1
//   node        = {7, 8, 7}
//   hist_index  = {0, 0, 1}     nodes 7 and 8 have the same distances to cluster 0
//   hist_off    = {0, 3, 5}
//   hist        = {0, 1, 2,     histogram 0: one member at distance 1, two at distance 2
//                  0, 2}        histogram 1: two members at distance 1
struct PairStats {
    std::vector<u64> cluster_off;  // one entry per cluster, plus one
    std::vector<u32> node;         // one entry per pair
    std::vector<u32> hist_index;   // one entry per pair
    std::vector<u64> hist_off;     // one entry per histogram, plus one
    std::vector<u32> hist;         // all histograms, one after the other

    size_t histogram_count() const { return hist_off.empty() ? 0 : hist_off.size() - 1; }

    HistogramView histogram(size_t h) const {
        return {hist.data() + hist_off[h], hist_off[h + 1] - hist_off[h]};
    }

    // Visit each candidate once per adjacent cluster. All indices are internal.
    template <class Visit>
    void for_each_pair(Visit visit) const {
        for (size_t c = 0; c + 1 < cluster_off.size(); ++c)
            for (u64 i = cluster_off[c]; i < cluster_off[c + 1]; ++i)
                visit(node[i], u32(c), hist_index[i]);
    }
};
