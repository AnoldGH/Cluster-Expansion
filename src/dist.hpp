// Stage 1: the `dist` subcommand.
#pragma once
#include <string>

struct DistOptions {
    std::string edgelist, clustering, stats_dir;
    bool unclustered = true, clustered = true;
    bool force = false;
    int threads = 0;
    double mem_gb = 16;
};
void run_dist(const DistOptions& o);
