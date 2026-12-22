// Shared types: input parsing, graph construction, and the on-disk statistics store.
#pragma once
#include <algorithm>
#include <cstdint>
#include <functional>
#include <parallel/algorithm>
#include <stdexcept>
#include <string>
#include <vector>

using u8 = uint8_t;
using u32 = uint32_t;
using u64 = uint64_t;
using i64 = int64_t;

constexpr u32 NONE = UINT32_MAX;

struct Error : std::runtime_error {
    using std::runtime_error::runtime_error;
};

double now_seconds();

// ---------- text input ----------

struct IdPair {
    i64 a, b;
};

// Reads the first two integer columns of a comma/tab/space delimited file.
// A non-numeric first line is a header; blank lines and '#' lines are skipped.
// `hash` receives a fingerprint of the file's bytes.
std::vector<IdPair> read_pairs(const std::string& path, bool is_clustering, u64& hash);

// ---------- network + clustering ----------

// Nodes are relabelled 0..n-1 in increasing order of original id, clusters likewise.
struct NodeTable {
    u64 graph_hash = 0, clustering_hash = 0;
    std::vector<i64> node_id;      // original id of each node
    std::vector<i64> cluster_id;   // original id of each cluster
    std::vector<u32> raw_cluster;  // input cluster of each node, or NONE
    std::vector<u32> cluster_size;

    // Members of singleton clusters are treated as unclustered.
    u32 core_cluster(u32 v) const {
        u32 c = raw_cluster[v];
        return (c == NONE || cluster_size[c] < 2) ? NONE : c;
    }
};

struct Graph {
    std::vector<u64> off;
    std::vector<u32> adj;  // simple, undirected, sorted
};

void build(std::vector<IdPair>&& edges, const std::vector<IdPair>& membership, NodeTable& t,
           Graph& g);

// ---------- statistics store ----------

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
std::string pairs_path(const std::string& dir, bool clustered);
bool file_exists(const std::string& path);

void save_nodes(const std::string& dir, const NodeTable& t);
NodeTable load_nodes(const std::string& dir);
// Reads only the header; returns false if the file does not exist.
bool peek_hashes(const std::string& path, u64& graph_hash, u64& clustering_hash);

void save_pairs(const std::string& dir, bool clustered, const NodeTable& t, const PairStats& s);
PairStats load_pairs(const std::string& dir, bool clustered, const NodeTable& t);

// ---------- subcommands ----------

struct DistOptions {
    std::string edgelist, clustering, stats_dir;
    bool unclustered = true, clustered = true;
    bool force = false;
    int threads = 0;
    double mem_gb = 16;
};
void run_dist(const DistOptions& o);

struct AssignOptions {
    std::string stats_dir, output, additions, stat = "median";
    bool overlap = false;
    bool unclustered = true, clustered = true;  // candidates (overlap only)
    double B = 0;
    u64 seed = 0;
};
void run_assign(const AssignOptions& o);
void run_dump(const std::string& stats_dir, const std::string& output);

// ---------- parallel sort ----------

// Not stable. Uses std::sort when threads <= 1.
template <typename It, typename Comp>
void par_sort(It first, It last, Comp comp, int threads) {
    if (threads > 1)
        __gnu_parallel::sort(first, last, comp,
                             __gnu_parallel::default_parallel_tag(threads));
    else
        std::sort(first, last, comp);
}

template <typename It>
void par_sort(It first, It last, int threads) {
    par_sort(first, last, std::less<>(), threads);
}
