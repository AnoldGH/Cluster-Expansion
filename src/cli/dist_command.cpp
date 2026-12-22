// CLI orchestration and cache reuse for the dist command.
#include "cli/dist_command.hpp"

#include <omp.h>
#include <json.hpp>

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

#include "distance/distance.hpp"
#include "io/cache.hpp"
#include "io/input.hpp"

namespace {

namespace fs = std::filesystem;

std::string hex_hash(u64 hash) {
    std::ostringstream out;
    out << std::hex << std::setw(16) << std::setfill('0') << hash;
    return out.str();
}

// Cache validation uses the HDF5 attributes. The JSON is for inspection.
void write_meta(const DistOptions& o, const NodeTable& nodes, const Graph& graph) {
    const nlohmann::json metadata = {
        {"edgelist", o.edgelist},
        {"clustering", o.clustering},
        {"hash_algorithm", "XXH3_64bits"},
        {"edgelist_hash", hex_hash(nodes.graph_hash)},
        {"clustering_hash", hex_hash(nodes.clustering_hash)},
        {"nodes", nodes.node_id.size()},
        {"edges", graph.num_edges()},
        {"clusters", nodes.cluster_id.size()},
        {"distance", "unweighted shortest path inside C + {x}"}
    };
    const auto path = fs::path(o.stats_dir) / "meta.json";
    std::ofstream out(path);
    out << metadata.dump(2) << '\n';
    out.close();
    if (!out) throw Error("cannot write " + path.string());
}

}  // namespace

void run_dist(const DistOptions& o) {
    if (o.threads > 0) omp_set_num_threads(o.threads);
    const double began = now_seconds();

    // Step 1: read the input files.
    NodeTable nodes;
    auto edges = read_pairs(o.edgelist, false, nodes.graph_hash);
    auto membership = read_pairs(o.clustering, true, nodes.clustering_hash);

    // Step 2: check if saved intermediate results are reusable.
    fs::create_directories(o.stats_dir);
    // A full replacement can recover even when the previous file is unreadable.
    const bool replace_all = o.force && o.scopes.clustered && o.scopes.unclustered;
    ScopeSet keep = replace_all ? ScopeSet{false, false} : cached_scopes(o.stats_dir, nodes, o.force);
    ScopeSet todo = o.scopes;
    for (Scope scope : ALL_SCOPES) {
        if (!todo.has(scope) || !keep.has(scope)) continue;
        if (o.force) {
            keep.remove(scope);
        } else {
            fprintf(stderr, "%s already computed, reusing\n", scope_name(scope).c_str());
            todo.remove(scope);
        }
    }
    if (todo.empty()) return;

    // Step 3: construct internal graph and cluster representations.
    Graph graph;
    build(std::move(edges), membership, nodes, graph);
    std::vector<augment::Row>().swap(membership);  // releases the memory
    fprintf(stderr, "loaded %zu nodes, %zu edges, %zu clusters in %.1fs\n", nodes.node_id.size(),
            graph.num_edges(), nodes.cluster_id.size(), now_seconds() - began);

    CacheWriter cache(o.stats_dir);
    cache.write_nodes(nodes, keep);
    compute_distances(graph, nodes, todo, o.mem_gb, [&](Scope scope, PairStats&& stats) {
        cache.write_pairs(scope, stats);
        fprintf(stderr, "%s: %zu pairs, %zu distinct histograms\n",
                scope_name(scope).c_str(), stats.node.size(),
                stats.histogram_count());
    }, /*progress=*/true);
    cache.commit();
    write_meta(o, nodes, graph);
    fprintf(stderr, "total %.1fs\n", now_seconds() - began);
}
