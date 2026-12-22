// CLI output and reporting for assign and dump.
#include "assign_command.hpp"
#include <cstdio>
#include <filesystem>
#include "selection.hpp"
#include "store.hpp"

namespace {

// A text file being written. Write to `f`, then call done(), which reports errors such as a
// full disk.
struct Output {
    std::string path;
    FILE* f;
    explicit Output(const std::string& p) : path(p), f(fopen(p.c_str(), "w")) {
        if (!f) throw Error("cannot write " + p);
    }
    ~Output() {
        if (f) fclose(f);
    }
    void done() {
        const bool bad = ferror(f);
        const int rc = fclose(f);
        f = nullptr;
        if (bad || rc != 0) throw Error("write failed: " + path);
    }
};

void write_clustering(const std::string& path, const NodeTable& nodes, const Selection& result) {
    Output out(path);
    fprintf(out.f, "node_id,cluster_id\n");
    for_each_membership(nodes, result, [&](i64 node, i64 cluster) {
        fprintf(out.f, "%ld,%ld\n", long(node), long(cluster));
    });
    out.done();
}

// Writes only the added memberships, with their distances (the --additions option).
void write_additions(const std::string& path, const NodeTable& nodes,
                     const std::vector<IndexedAddition>& added) {
    Output out(path);
    fprintf(out.f, "node_id,cluster_id,distance\n");
    for (const IndexedAddition& a : added)
        fprintf(out.f, "%ld,%ld,%.17g\n", long(nodes.node_id[a.node]),
                long(nodes.cluster_id[a.cluster]), a.dist);
    out.done();
}

// Prints a summary to stderr: how many memberships were added, how node coverage changed,
// and, in disjoint mode, how many placements were decided by a random tie-break.
void report(const AssignOptions& o, const NodeTable& nodes, const std::vector<IndexedAddition>& added,
            size_t tied) {
    const size_t n = nodes.node_id.size();
    size_t covered = 0;          // nodes in a cluster before (singletons do not count)
    size_t nodes_added = 0;      // nodes with at least one addition
    size_t newly_covered = 0;    // those of them that were unclustered before
    for (u32 node = 0; node < n; node++) covered += nodes.core_cluster(node) != NONE;
    std::vector<bool> joined(n, false);
    for (const IndexedAddition& a : added) {
        if (joined[a.node]) continue;
        joined[a.node] = true;
        nodes_added++;
        newly_covered += nodes.core_cluster(a.node) == NONE;
    }

    const double percent = n ? 100.0 / double(n) : 0;
    fprintf(stderr, "%s, %s <= %g\n", o.overlap ? "overlap" : "disjoint", o.stat.c_str(), o.B);
    fprintf(stderr, "  memberships added: %zu (%zu nodes, %zu previously unclustered)\n",
            added.size(), nodes_added, newly_covered);
    fprintf(stderr, "  node coverage: %.2f%% -> %.2f%%\n", percent * double(covered),
            percent * double(covered + newly_covered));
    if (!o.overlap)
        fprintf(stderr, "  placed by random tie-break: %zu (%.1f%% of added nodes)\n", tied,
                added.empty() ? 0.0 : 100.0 * double(tied) / double(added.size()));
}

}  // namespace

void run_assign(const AssignOptions& o) {
    const Statistic stat(o.stat);
    const NodeTable nodes = load_nodes(o.stats_dir);
    Selection result;
    if (o.overlap) {
        for (Scope scope : ALL_SCOPES)
            if (o.candidates.has(scope))
                append_overlap(result, load_pairs(o.stats_dir, scope, nodes), stat, o.B);
    } else {
        const auto stats = load_pairs(o.stats_dir, Scope::Unclustered, nodes);
        result = select_disjoint(nodes, stats, stat, o.B, o.seed);
    }
    write_clustering(o.output, nodes, result);
    if (!o.additions.empty()) write_additions(o.additions, nodes, result.added);
    report(o, nodes, result.added, result.tied);
}

void run_dump(const std::string& stats_dir, const std::string& output) {
    const NodeTable nodes = load_nodes(stats_dir);
    Output out(output);
    fprintf(out.f, "node_id,cluster_id,unreachable,histogram\n");
    bool any = false;
    for (Scope scope : ALL_SCOPES) {
        if (!std::filesystem::exists(pairs_path(stats_dir, scope))) continue;
        any = true;
        const PairStats stats = load_pairs(stats_dir, scope, nodes);
        stats.for_each_pair([&](u32 node, u32 cluster, u32 hist) {
            const auto view = stats.histogram(hist);
            fprintf(out.f, "%ld,%ld,%u,", long(nodes.node_id[node]),
                    long(nodes.cluster_id[cluster]), view.bins[0]);
            for (size_t d = 1; d < view.size; ++d)
                fprintf(out.f, d == 1 ? "%u" : " %u", view.bins[d]);
            fputc('\n', out.f);
        });
    }
    if (!any) throw Error("no distances stored in " + stats_dir);
    out.done();
}
