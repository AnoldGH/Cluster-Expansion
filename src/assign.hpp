// Stage 2: the `assign` and `dump` subcommands.
#pragma once
#include <string>

#include "types.hpp"

struct AssignOptions {
    std::string stats_dir, output, additions, stat = "median";
    bool overlap = false;
    bool unclustered = true, clustered = true;  // candidates (overlap only)
    double B = 0;
    u64 seed = 0;
};
void run_assign(const AssignOptions& o);
void run_dump(const std::string& stats_dir, const std::string& output);
