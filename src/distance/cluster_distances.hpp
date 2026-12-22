// Distances from every candidate node to one cluster.
//
// Vocabulary used throughout stage 1, for a cluster C:
//   member          a node in C. Within C, members are also numbered 0..|C|-1 (their
//                   "local" number).
//   candidate       a node outside C with at least one neighbour in C. Only candidates can
//                   be added to C.
//   attachment set  the members adjacent to a candidate. Every path from the candidate
//                   into C starts through one of them, so candidates with the same
//                   attachment set have the same distances to C and are computed once.
//   boundary edge   an edge between a candidate and a member.
//   histogram       how many members are at each distance from a candidate (Hist, bfs.hpp).
//   batch           up to BATCH_SIZE attachment sets that are searched together.
//
// Example: C = {a, b, c} is a path a-b-c. Node x is adjacent to a, and y is adjacent to a
// and c. Both are candidates, with attachment sets {a} and {a, c}. The distances from x are
// 1, 2, 3 and those from y are 1, 2, 1.
#pragma once
#include <vector>

#include "bfs/bfs.hpp"
#include "graph/graph.hpp"
#include "common/scope.hpp"
#include "common/types.hpp"

// The network organized by cluster. Members of singleton clusters count as unclustered.
// Keeps a reference to the graph, which must exist for as long as the index is used.
struct ClusterIndex {
    const Graph& graph;
    std::vector<u32> cluster;     // cluster[v]: the cluster of node v, or NONE
    std::vector<u64> member_off;  // cluster c has members[member_off[c]], ...,
    std::vector<u32> members;     //   members[member_off[c+1] - 1], in increasing order
    std::vector<u32> local;       // local[v]: the local number of node v within its cluster
    ScopeSet scopes;              // which nodes may be candidates in this run

    // Whether node v is unclustered or in some cluster.
    Scope scope(u32 v) const {
        return cluster[v] == NONE ? Scope::Unclustered : Scope::Clustered;
    }
    // Number of members of cluster c.
    u64 size(u32 c) const { return member_off[c + 1] - member_off[c]; }
    // Whether node v may be a candidate in this run.
    bool wanted(u32 v) const { return scopes.has(scope(v)); }
};

// Groups the nodes by cluster. `scopes` says which nodes may be candidates.
ClusterIndex make_cluster_index(const Graph& graph, const NodeTable& nodes, ScopeSet scopes);

// The distances from all candidates of one cluster.
// The histogram of candidate node[j] is hists[hist_index[j]].
struct ClusterResult {
    std::vector<u32> node;        // the candidates, in increasing order
    std::vector<u32> hist_index;  // one entry per candidate
    std::vector<Hist> hists;      // one entry per distinct attachment set
};

// Computes the distances from all candidates of cluster c, using only paths inside
// C + {candidate}.
//
// Inputs:
//   index    the network organized by cluster
//   c        the cluster
//   threads  number of threads to use; does not affect the result
// Returns an empty result if the cluster has no candidates.
//
// With threads = 1, it can be called for different clusters at the same time.
ClusterResult compute_cluster_distances(const ClusterIndex& index, u32 c, int threads, bool progress);
