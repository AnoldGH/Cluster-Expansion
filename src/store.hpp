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
#include "pairs.hpp"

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
