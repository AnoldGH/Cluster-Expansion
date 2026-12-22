#pragma once
#include <functional>
#include "graph/graph.hpp"
#include "distance/pair_stats.hpp"
#include "common/scope.hpp"

// Each requested scope is delivered once, even if empty. The receiver may
// retain the table or serialize it immediately to limit peak memory.
using ReceivePairs = std::function<void(Scope, PairStats&&)>;
void compute_distances(const Graph& graph, const NodeTable& nodes, ScopeSet scopes,
                       double mem_gb, const ReceivePairs& receive, bool progress = false);
