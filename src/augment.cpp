#include "cluster_augment/augment.hpp"

#include <map>

#include "distance/distance.hpp"
#include "assignment/selection.hpp"
#include "io/cache.hpp"

namespace augment {
namespace {

// Record whether to consider unclustered / clustered nodes
ScopeSet scopes(Candidates c) {
    return {c != Candidates::Clustered, c != Candidates::Unclustered};
}

// Build user-facing results
Result build_result(const NodeTable& nodes, const Selection& selection) {
    Result result;
    result.ties = selection.tied;
    for_each_membership(nodes, selection, [&](Id node, Id cluster) {
        result.memberships.push_back({node, cluster});
    });
    result.additions.reserve(selection.added.size());
    for (const auto& a : selection.added)
        result.additions.push_back({nodes.node_id[a.node], nodes.cluster_id[a.cluster], a.dist});
    return result;
}

}  // namespace

struct Distances::Data {
    NodeTable nodes;
    std::map<Scope, PairStats> tables;

    const PairStats& require(Scope scope) const {
        const auto it = tables.find(scope);
        if (it == tables.end()) throw Error("missing distances for " + scope_name(scope) + " nodes");
        return it->second;
    }
};

Distances Distances::compute(std::vector<Row> edges, std::vector<Row> memberships,
                             Candidates candidates, double mem_gb) {
    auto data = std::make_shared<Data>();
    Graph graph;
    build(std::move(edges), memberships, data->nodes, graph);
    std::vector<Row>().swap(memberships);
    compute_distances(graph, data->nodes, scopes(candidates), mem_gb,
                      [&](Scope scope, PairStats&& pairs) {
                          data->tables.emplace(scope, std::move(pairs));
                      });
    return Distances(data);
}

Distances Distances::load(const std::string& dir, Candidates candidates) {
    auto data = std::make_shared<Data>();
    data->nodes = load_nodes(dir);
    for (Scope scope : ALL_SCOPES)
        if (scopes(candidates).has(scope))
            data->tables.emplace(scope, load_pairs(dir, scope, data->nodes));
    return Distances(data);
}

Result Distances::disjoint(double threshold, const std::string& stat, std::uint64_t seed) const {
    const auto& pairs = data_->require(Scope::Unclustered);
    return build_result(data_->nodes,
                        select_disjoint(data_->nodes, pairs, Statistic(stat), threshold, seed));
}

Result Distances::overlap(double threshold, const std::string& stat, Candidates candidates) const {
    const Statistic summarize(stat);
    Selection result;
    for (Scope scope : ALL_SCOPES)
        if (scopes(candidates).has(scope))
            append_overlap(result, data_->require(scope), summarize, threshold);
    return build_result(data_->nodes, result);
}

void Distances::for_each_distance(const std::string& stat,
                                  const std::function<void(Id, Id, double)>& visit) const {
    const Statistic summarize(stat);
    const auto& nodes = data_->nodes;
    for (const auto& entry : data_->tables) {
        const auto& pairs = entry.second;
        pairs.for_each_pair([&](u32 v, u32 c, u32 h) {
            const auto view = pairs.histogram(h);
            visit(nodes.node_id[v], nodes.cluster_id[c], summarize(view.bins, view.size));
        });
    }
}

}  // namespace augment
