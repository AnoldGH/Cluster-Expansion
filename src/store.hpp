// The statistics directory: results of stage 1, read by stage 2.
#pragma once
#include <string>
#include <vector>

#include "graph.hpp"
#include "scope.hpp"
#include "types.hpp"

// One entry per (candidate node x, cluster C) with x outside C and adjacent to C.
// Pairs are grouped by cluster: cluster c owns [cluster_off[c], cluster_off[c+1]).
// Pairs with the same attachment set share a histogram. Histogram h is
// hist[hist_off[h] .. hist_off[h+1]): the first value counts unreachable members,
// the value at index d >= 1 counts members at distance d.
struct PairStats {
    std::vector<u64> cluster_off;
    std::vector<u32> node;
    std::vector<u32> hist_index;
    std::vector<u64> hist_off;
    std::vector<u32> hist;
};

std::string nodes_path(const std::string& dir);
std::string pairs_path(const std::string& dir, Scope scope);
bool file_exists(const std::string& path);

void save_nodes(const std::string& dir, const NodeTable& nodes);
NodeTable load_nodes(const std::string& dir);
// Reads only the header; returns false if the file does not exist.
bool peek_hashes(const std::string& path, u64& graph_hash, u64& clustering_hash);

void save_pairs(const std::string& dir, Scope scope, const NodeTable& nodes, const PairStats& s);
PairStats load_pairs(const std::string& dir, Scope scope, const NodeTable& nodes);
