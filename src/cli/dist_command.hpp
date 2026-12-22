// Stage 1: the `dist` subcommand.
#pragma once
#include <string>

#include "common/scope.hpp"

// The command-line options of `dist`.
struct DistOptions {
    std::string edgelist, clustering;  // input files
    std::string stats_dir;             // output directory
    ScopeSet scopes;                   // which nodes to compute distances for
    bool force = false;                // recompute, replacing existing results
    int threads = 0;                   // 0 means all available
    double mem_gb = 16;                // limit on the search's working memory
};

// Computes and saves the distances, reusing saved results for the same inputs.
void run_dist(const DistOptions& o);
