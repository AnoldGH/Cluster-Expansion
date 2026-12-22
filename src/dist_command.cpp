// CLI orchestration and cache reuse for the dist command.
#include "dist_command.hpp"

#include <omp.h>
#include <sys/stat.h>

#include <cerrno>
#include <cstdio>
#include <cstring>

#include "distance.hpp"
#include "store.hpp"

namespace {

// Escapes quotes and backslashes, so that a file path can be put in a JSON string.
std::string json_escape(const std::string& s) {
    std::string out;
    for (char ch : s) {
        if (ch == '"' || ch == '\\') out += '\\';
        out += ch;
    }
    return out;
}

// Writes meta.json, which tells people what a statistics directory was computed from. The
// program never reads it; it checks the hashes stored in the .bin files instead.
void write_meta(const DistOptions& o, const NodeTable& nodes, const Graph& graph) {
    const std::string path = o.stats_dir + "/meta.json";
    FILE* f = fopen(path.c_str(), "w");
    if (!f) throw Error("cannot write " + path);
    fprintf(f,
            "{\n  \"edgelist\": \"%s\",\n  \"clustering\": \"%s\",\n"
            "  \"edgelist_hash\": \"%016lx\",\n  \"clustering_hash\": \"%016lx\",\n"
            "  \"nodes\": %zu,\n  \"edges\": %zu,\n  \"clusters\": %zu,\n"
            "  \"distance\": \"unweighted shortest path inside C + {x}\"\n}\n",
            json_escape(o.edgelist).c_str(), json_escape(o.clustering).c_str(), nodes.graph_hash,
            nodes.clustering_hash, nodes.node_id.size(), graph.adj.size() / 2,
            nodes.cluster_id.size());
    if (fclose(f) != 0) throw Error("cannot write " + path);
}

// Decides which scopes still have to be computed, given what the statistics directory
// already holds. Also creates the directory if it does not exist.
//
// `nodes` only needs its two hashes, which identify the input files.
//
//   directory holds               without --force          with --force
//   nothing                       compute everything       compute everything
//   results for the same inputs   compute what is missing  compute everything
//   results for other inputs      error                    delete them, compute everything
//
// "Everything" means the scopes requested with --scope.
ScopeSet plan_reuse(const DistOptions& o, const NodeTable& nodes) {
    if (mkdir(o.stats_dir.c_str(), 0777) != 0 && errno != EEXIST)
        throw Error("cannot create " + o.stats_dir + ": " + strerror(errno));

    ScopeSet todo = o.scopes;
    u64 graph_hash, clustering_hash;
    if (!peek_hashes(nodes_path(o.stats_dir), graph_hash, clustering_hash)) return todo;

    const bool same_inputs =
        graph_hash == nodes.graph_hash && clustering_hash == nodes.clustering_hash;
    if (!same_inputs) {
        if (!o.force)
            throw Error(o.stats_dir +
                        " holds distances for a different network or clustering; use another "
                        "--stats-dir, or --force to replace them");
        for (Scope s : ALL_SCOPES) remove(pairs_path(o.stats_dir, s).c_str());
        return todo;
    }
    if (o.force) return todo;
    for (Scope s : ALL_SCOPES) {
        const std::string path = pairs_path(o.stats_dir, s);
        if (!todo.has(s) || !file_exists(path)) continue;
        fprintf(stderr, "%s already computed, reusing\n", path.c_str());
        todo.remove(s);
    }
    return todo;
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
    const ScopeSet todo = plan_reuse(o, nodes);
    if (todo.empty()) return;

    // Step 3: construct internal graph and cluster representations.
    Graph graph;
    build(std::move(edges), membership, nodes, graph);
    std::vector<IdPair>().swap(membership);  // releases the memory
    fprintf(stderr, "loaded %zu nodes, %zu edges, %zu clusters in %.1fs\n", nodes.node_id.size(),
            graph.adj.size() / 2, nodes.cluster_id.size(), now_seconds() - began);

    bool first = true;
    compute_distances(graph, nodes, todo, o.mem_gb, [&](Scope scope, PairStats&& stats) {
        if (first) {
            save_nodes(o.stats_dir, nodes);
            write_meta(o, nodes, graph);
            first = false;
        }
        save_pairs(o.stats_dir, scope, nodes, stats);
        fprintf(stderr, "%s: %zu pairs, %zu distinct histograms\n",
                pairs_path(o.stats_dir, scope).c_str(), stats.node.size(),
                stats.histogram_count());
    }, /*progress=*/true);
    fprintf(stderr, "total %.1fs\n", now_seconds() - began);
}
