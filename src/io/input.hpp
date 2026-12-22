// Reading edge lists and clusterings from text files.
#pragma once
#include <string>
#include <vector>

#include "common/types.hpp"
#include "cluster_augment/augment.hpp"

// One row of an input file, with original ids:
//   edge list   a = source node, b = target node
//   clustering  a = node, b = cluster
using IdPair = augment::Row;

// Reads the first two columns of a text file, which must be integers.
//
// Columns are separated by commas, tabs, spaces or semicolons; further columns are ignored.
// If the first line is not numeric, it is taken as the header. Blank lines and lines
// starting with '#' are skipped, but a '#' line before the header is not supported.
//
// Inputs:
//   path           the file
//   is_clustering  whether to check that the header does not have the columns swapped
// Outputs:
//   return value   the rows, in file order
//   hash           a fingerprint of the file's contents: it changes if the file changes
//
// Throws if the file cannot be read or a line is malformed.
std::vector<IdPair> read_pairs(const std::string& path, bool is_clustering, u64& hash);
