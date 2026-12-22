// Which candidate nodes are considered: those outside every cluster, those inside another
// cluster, or both.
#pragma once
#include <string>

enum class Scope { Unclustered, Clustered };

constexpr Scope ALL_SCOPES[] = {Scope::Unclustered, Scope::Clustered};

inline std::string scope_name(Scope s) {
    return s == Scope::Clustered ? "clustered" : "unclustered";
}

struct ScopeSet {
    bool unclustered = true, clustered = true;

    bool has(Scope s) const { return s == Scope::Clustered ? clustered : unclustered; }
    void remove(Scope s) { (s == Scope::Clustered ? clustered : unclustered) = false; }
    bool empty() const { return !unclustered && !clustered; }
};
