// Stage 2: the `assign` and `dump` subcommands.
#pragma once
#include <string>

#include "common/scope.hpp"
#include "common/types.hpp"

// The command-line options of `assign`.
struct AssignOptions {
    std::string stats_dir;        // where `dist` saved the distances
    std::string output;           // the new clustering
    std::string additions;        // optional extra file listing only the added memberships
    std::string stat = "median";  // how to summarize distances; see statistic.hpp
    bool overlap = false;         // --mode overlap (true) or disjoint (false)
    ScopeSet candidates;          // which nodes may be added (overlap mode only)
    double B = 0;                 // largest distance at which a node is added
    u64 seed = 0;                 // for random tie-breaking (disjoint mode only)
};

// Writes the clustering obtained by adding nodes to clusters within distance B.
void run_assign(const AssignOptions& o);

// Writes all saved histograms to a CSV file, for inspection.
void run_dump(const std::string& stats_dir, const std::string& output);
