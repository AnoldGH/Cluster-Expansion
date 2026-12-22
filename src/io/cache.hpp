#pragma once
#include <string>
#include "graph/graph.hpp"
#include "distance/pair_stats.hpp"
#include "common/scope.hpp"

// Scopes available for these inputs. A changed input requires --force.
ScopeSet cached_scopes(const std::string& dir, const NodeTable& nodes, bool force);

// Build a replacement statistics.h5 alongside the previous snapshot.
// Keep any reusable groups, then write one computed scope at a time.
class CacheWriter {
    std::string path, temporary;
public:
    explicit CacheWriter(const std::string& dir);
    CacheWriter(const CacheWriter&) = delete;
    CacheWriter& operator=(const CacheWriter&) = delete;
    ~CacheWriter();
    void write_nodes(const NodeTable& nodes, ScopeSet keep);
    void write_pairs(Scope scope, const PairStats& stats);
    void commit();
};

NodeTable load_nodes(const std::string& dir);
PairStats load_pairs(const std::string& dir, Scope scope, const NodeTable& nodes);
