// The statistics directory (--stats-dir): written by stage 1, read by stage 2.
//
//   nodes.bin        the node table, including the input clustering
//   unclustered.bin  distances from unclustered candidates
//   clustered.bin    distances from candidates that are in another cluster
//   meta.json        a description for people; not read by the program
//
// Every .bin file starts with the hashes of the two input files, so results computed from
// different inputs are never mixed.
#pragma once
#include <string>
#include <vector>

#include "graph.hpp"
#include "scope.hpp"
#include "types.hpp"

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
};

// File names within the statistics directory `dir`.
std::string nodes_path(const std::string& dir);
std::string pairs_path(const std::string& dir, Scope scope);

bool file_exists(const std::string& path);

// Saving replaces an existing file, and only once the new one is complete. Loading throws if
// the file is missing or damaged.
void save_nodes(const std::string& dir, const NodeTable& nodes);
NodeTable load_nodes(const std::string& dir);

// Reads only the two input hashes of a .bin file. Returns false if the file does not exist.
bool peek_hashes(const std::string& path, u64& graph_hash, u64& clustering_hash);

// `nodes` supplies the input hashes: they are written when saving, and must match when
// loading.
void save_pairs(const std::string& dir, Scope scope, const NodeTable& nodes,
                const PairStats& stats);
PairStats load_pairs(const std::string& dir, Scope scope, const NodeTable& nodes);
