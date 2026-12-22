// Reading edge lists and clusterings from text files.
#pragma once
#include <string>
#include <vector>

#include "types.hpp"

struct IdPair {
    i64 a, b;
};

// Reads the first two integer columns of a comma/tab/space delimited file.
// A non-numeric first line is a header; blank lines and '#' lines are skipped.
// `hash` receives a fingerprint of the file's bytes.
std::vector<IdPair> read_pairs(const std::string& path, bool is_clustering, u64& hash);
