// Stage 2 of the program: the `assign` and `dump` subcommands.
//
// `assign` loads the saved histograms, turns each into a single distance (for example the
// median), and adds nodes to clusters that are within distance B. No distances are
// recomputed, so it is quick to repeat with another B or statistic.
//
// run_assign, near the end of the file, is the place to start reading.
#include "assign.hpp"

#include <cstdio>
#include <vector>

#include "statistic.hpp"
#include "store.hpp"

namespace {

// A standard mixing function (SplitMix64): similar inputs give unrelated outputs.
u64 splitmix64(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// A pseudo-random number that depends only on the seed, the node and the cluster (original
// ids). Among tied clusters, the one with the smallest number wins, which gives each the
// same chance. The winner does not depend on B or on the order of processing.
//
// Changing this function changes which cluster wins a tie for a given seed.
u64 tie_break_hash(u64 seed, i64 node_id, i64 cluster_id) {
    return splitmix64(splitmix64(splitmix64(seed) ^ u64(node_id)) ^ u64(cluster_id));
}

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

// One node being added to one cluster, with its distance to that cluster. The node and the
// cluster are internal numbers, not original ids.
struct Addition {
    u32 node, cluster;
    double dist;
};

// Calls visit(node, cluster, hist_index) once for every saved (node, cluster) pair.
template <typename Visit>
void for_each_pair(const PairStats& stats, Visit visit) {
    for (u32 cluster = 0; cluster + 1 < stats.cluster_off.size(); cluster++)
        for (u64 i = stats.cluster_off[cluster]; i < stats.cluster_off[cluster + 1]; i++)
            visit(stats.node[i], cluster, stats.hist_index[i]);
}

// Turns every saved histogram into a single distance, using the chosen statistic.
// Returns one distance per histogram, so a pair's distance is result[hist_index].
std::vector<double> summarize(const PairStats& stats, const Statistic& stat) {
    std::vector<double> dist(stats.hist_off.size() - 1);
    for (size_t h = 0; h < dist.size(); h++)
        dist[h] = stat(stats.hist.data() + stats.hist_off[h],
                       stats.hist_off[h + 1] - stats.hist_off[h]);
    return dist;
}

// Overlap mode: adds every candidate to every cluster within distance B. A node can be added
// to several clusters, and may already be in one.
//
// Inputs: the options (B, candidates, stats_dir), the node table and the chosen statistic.
std::vector<Addition> select_overlap(const AssignOptions& o, const NodeTable& nodes,
                                     const Statistic& stat) {
    std::vector<Addition> added;
    for (Scope scope : ALL_SCOPES) {
        if (!o.candidates.has(scope)) continue;
        const PairStats stats = load_pairs(o.stats_dir, scope, nodes);
        const std::vector<double> dist = summarize(stats, stat);
        for_each_pair(stats, [&](u32 node, u32 cluster, u32 hist) {
            // The second test matters only for --B inf: unreachable is never close enough.
            if (dist[hist] <= o.B && dist[hist] < INF)
                added.push_back({node, cluster, dist[hist]});
        });
    }
    return added;
}

// Disjoint mode: adds each unclustered node to its closest cluster, if that is within
// distance B. Nodes already in a cluster are left alone.
//
// Inputs: the options (B, seed, stats_dir), the node table and the chosen statistic.
// Outputs:
//   return value  at most one addition per node, in increasing order of node
//   tied          number of added nodes that had several equally close clusters
//
// The closest cluster is chosen before looking at B. Raising B therefore only adds nodes; it
// never moves a node to a different cluster.
std::vector<Addition> select_disjoint(const AssignOptions& o, const NodeTable& nodes,
                                      const Statistic& stat, size_t& tied) {
    // The closest cluster found so far for one node.
    struct Best {
        double dist = INF;
        u64 hash = 0;        // tie_break_hash of that cluster
        u32 cluster = NONE;
        u32 num_closest = 0;  // how many clusters are at this distance
    };
    std::vector<Best> best(nodes.node_id.size());
    const PairStats stats = load_pairs(o.stats_dir, Scope::Unclustered, nodes);
    const std::vector<double> dist = summarize(stats, stat);

    // Step 1: find the closest cluster of every node.
    for_each_pair(stats, [&](u32 node, u32 cluster, u32 hist) {
        Best& closest = best[node];
        const double d = dist[hist];
        if (d == INF || d > closest.dist) return;
        const u64 hash = tie_break_hash(o.seed, nodes.node_id[node], nodes.cluster_id[cluster]);
        if (d < closest.dist) {
            closest = {d, hash, cluster, 1};
            return;
        }
        // A tie: the cluster with the smaller hash wins.
        closest.num_closest++;
        if (hash < closest.hash) {
            closest.hash = hash;
            closest.cluster = cluster;
        }
    });

    // Step 2: keep those within distance B.
    std::vector<Addition> added;
    tied = 0;
    for (u32 node = 0; node < best.size(); node++)
        if (best[node].cluster != NONE && best[node].dist <= o.B) {
            added.push_back({node, best[node].cluster, best[node].dist});
            tied += best[node].num_closest > 1;
        }
    return added;
}

// Writes the new clustering: the rows of the input clustering, then one row per addition.
//
// One kind of input row is left out: if a node was alone in its cluster and has now joined
// another cluster, its old singleton cluster disappears.
void write_clustering(const std::string& path, const NodeTable& nodes,
                      const std::vector<Addition>& added) {
    std::vector<bool> joined(nodes.node_id.size(), false);
    for (const Addition& a : added) joined[a.node] = true;

    Output out(path);
    fprintf(out.f, "node_id,cluster_id\n");
    for (u32 node = 0; node < joined.size(); node++) {
        const u32 cluster = nodes.raw_cluster[node];
        if (cluster == NONE) continue;
        const bool was_alone = nodes.core_cluster(node) == NONE;
        if (was_alone && joined[node]) continue;
        fprintf(out.f, "%ld,%ld\n", long(nodes.node_id[node]), long(nodes.cluster_id[cluster]));
    }
    for (const Addition& a : added)
        fprintf(out.f, "%ld,%ld\n", long(nodes.node_id[a.node]), long(nodes.cluster_id[a.cluster]));
    out.done();
}

// Writes only the added memberships, with their distances (the --additions option).
void write_additions(const std::string& path, const NodeTable& nodes,
                     const std::vector<Addition>& added) {
    Output out(path);
    fprintf(out.f, "node_id,cluster_id,distance\n");
    for (const Addition& a : added)
        fprintf(out.f, "%ld,%ld,%.17g\n", long(nodes.node_id[a.node]),
                long(nodes.cluster_id[a.cluster]), a.dist);
    out.done();
}

// Prints a summary to stderr: how many memberships were added, how node coverage changed,
// and, in disjoint mode, how many placements were decided by a random tie-break.
void report(const AssignOptions& o, const NodeTable& nodes, const std::vector<Addition>& added,
            size_t tied) {
    const size_t n = nodes.node_id.size();
    size_t covered = 0;          // nodes in a cluster before (singletons do not count)
    size_t nodes_added = 0;      // nodes with at least one addition
    size_t newly_covered = 0;    // those of them that were unclustered before
    for (u32 node = 0; node < n; node++) covered += nodes.core_cluster(node) != NONE;
    std::vector<bool> joined(n, false);
    for (const Addition& a : added) {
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
    size_t tied = 0;
    const std::vector<Addition> added = o.overlap ? select_overlap(o, nodes, stat)
                                                  : select_disjoint(o, nodes, stat, tied);
    write_clustering(o.output, nodes, added);
    if (!o.additions.empty()) write_additions(o.additions, nodes, added);
    report(o, nodes, added, tied);
}

void run_dump(const std::string& stats_dir, const std::string& output) {
    const NodeTable nodes = load_nodes(stats_dir);
    Output out(output);
    fprintf(out.f, "node_id,cluster_id,unreachable,histogram\n");
    bool any = false;
    for (Scope scope : ALL_SCOPES) {
        if (!file_exists(pairs_path(stats_dir, scope))) continue;
        any = true;
        const PairStats stats = load_pairs(stats_dir, scope, nodes);
        for_each_pair(stats, [&](u32 node, u32 cluster, u32 hist) {
            // The first number is the unreachable count; the rest are the counts at distance
            // 1, 2, ..., written with spaces in between.
            const u64 first = stats.hist_off[hist], end = stats.hist_off[hist + 1];
            fprintf(out.f, "%ld,%ld,%u,", long(nodes.node_id[node]),
                    long(nodes.cluster_id[cluster]), stats.hist[first]);
            for (u64 i = first + 1; i < end; i++)
                fprintf(out.f, i == first + 1 ? "%u" : " %u", stats.hist[i]);
            fputc('\n', out.f);
        });
    }
    if (!any) throw Error("no distances stored in " + stats_dir);
    out.done();
}
