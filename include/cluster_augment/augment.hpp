#pragma once

#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>
#include <utility>

namespace augment {

using Id = std::int64_t;
struct Row { Id a, b; };  // (source, target) or (node, cluster)
struct Membership { Id node, cluster; };
struct Addition { Id node, cluster; double distance; };

enum class Candidates { Unclustered, Clustered, All };

struct Result {
    std::vector<Membership> memberships;  // entire augmented clustering
    std::vector<Addition> additions;       // just the new memberships
    std::size_t ties = 0;                  // disjoint placements decided by seed
};

// Immutable snapshot. Copies share the graph's original labels and histograms.
// Each assignment starts from the input clustering. Missing scopes throw.
class Distances {
public:
    // Move large inputs into compute to avoid copying. mem_gb budgets BFS state.
    static Distances compute(std::vector<Row> edges, std::vector<Row> memberships,
                             Candidates candidates = Candidates::All, double mem_gb = 16);
    static Distances load(const std::string& stats_dir, Candidates candidates = Candidates::All);

    // Statistics are median, mean, max or q<fraction> with 0 < fraction <= 1.
    Result disjoint(double threshold, const std::string& stat = "median",
                    std::uint64_t seed = 0) const;
    Result overlap(double threshold, const std::string& stat = "median",
                   Candidates candidates = Candidates::All) const;

    // Visit every stored candidate with its score, including infinite scores.
    // The callback receives original IDs and may copy each value freely.
    void for_each_distance(const std::string& stat,
                           const std::function<void(Id, Id, double)>& visit) const;

private:
    struct Data;
    explicit Distances(std::shared_ptr<const Data> data) : data_(std::move(data)) {}
    std::shared_ptr<const Data> data_;
};

}  // namespace augment
