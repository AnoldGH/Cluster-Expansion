// Which nodes are considered for adding to clusters.
//
// Disjoint mode needs only unclustered nodes; overlap mode can use both kinds. Distances are
// computed and saved separately for each, so that neither is computed without need.
#pragma once
#include <string>

//   Unclustered  nodes in no cluster, or alone in their cluster
//   Clustered    nodes in a cluster of two or more (considered for other clusters)
enum class Scope { Unclustered, Clustered };

// For looping over both.
constexpr Scope ALL_SCOPES[] = {Scope::Unclustered, Scope::Clustered};

// The name used in options, messages and file names.
inline std::string scope_name(Scope s) {
    return s == Scope::Clustered ? "clustered" : "unclustered";
}

// Neither, one or both of the scopes.
struct ScopeSet {
    bool unclustered = true, clustered = true;

    bool has(Scope s) const { return s == Scope::Clustered ? clustered : unclustered; }
    void remove(Scope s) { (s == Scope::Clustered ? clustered : unclustered) = false; }
    bool empty() const { return !unclustered && !clustered; }
};
