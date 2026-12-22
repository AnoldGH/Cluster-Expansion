// Stage 2: turn stored histograms into an augmented clustering.
#include "assign.hpp"

#include <cstdio>
#include <vector>

#include "statistic.hpp"
#include "store.hpp"

namespace {

u64 splitmix64(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Changing this changes which cluster wins a tie for a given seed.
u64 tie_break_hash(u64 seed, i64 node_id, i64 cluster_id) {
    return splitmix64(splitmix64(splitmix64(seed) ^ u64(node_id)) ^ u64(cluster_id));
}

// A text file being written; done() reports errors such as a full disk.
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

// A new membership: internal node and cluster indices.
struct Addition {
    u32 node, cluster;
    double dist;
};

// Calls f(node, cluster, histogram index) for each stored pair.
template <typename F>
void for_each_pair(const PairStats& s, F f) {
    for (u32 c = 0; c + 1 < s.cluster_off.size(); c++)
        for (u64 i = s.cluster_off[c]; i < s.cluster_off[c + 1]; i++)
            f(s.node[i], c, s.hist_index[i]);
}

// The chosen statistic of every stored histogram.
std::vector<double> summarize(const PairStats& s, const Statistic& stat) {
    std::vector<double> value(s.hist_off.size() - 1);
    for (size_t h = 0; h < value.size(); h++)
        value[h] = stat(s.hist.data() + s.hist_off[h], s.hist_off[h + 1] - s.hist_off[h]);
    return value;
}

// Every pair within distance B.
std::vector<Addition> select_overlap(const AssignOptions& o, const NodeTable& nodes,
                                     const Statistic& stat) {
    std::vector<Addition> added;
    for (Scope scope : ALL_SCOPES) {
        if (!o.candidates.has(scope)) continue;
        const PairStats s = load_pairs(o.stats_dir, scope, nodes);
        const std::vector<double> dist = summarize(s, stat);
        for_each_pair(s, [&](u32 x, u32 c, u32 h) {
            if (dist[h] <= o.B && dist[h] < INF) added.push_back({x, c, dist[h]});
        });
    }
    return added;
}

// The closest cluster of each unclustered node, if within distance B. `tied` receives the
// number of added nodes that had more than one closest cluster.
//
// Ties go to the cluster with the smallest hash of (seed, node, cluster): a uniform
// choice that does not depend on B, so raising B only ever adds nodes.
std::vector<Addition> select_disjoint(const AssignOptions& o, const NodeTable& nodes,
                                      const Statistic& stat, size_t& tied) {
    struct Best {
        double dist = INF;
        u64 key = 0;
        u32 cluster = NONE, ties = 0;
    };
    std::vector<Best> best(nodes.node_id.size());
    const PairStats s = load_pairs(o.stats_dir, Scope::Unclustered, nodes);
    const std::vector<double> dist = summarize(s, stat);
    for_each_pair(s, [&](u32 x, u32 c, u32 h) {
        Best& b = best[x];
        const double d = dist[h];
        if (d == INF || d > b.dist) return;
        const u64 key = tie_break_hash(o.seed, nodes.node_id[x], nodes.cluster_id[c]);
        if (d < b.dist) {
            b = {d, key, c, 1};
            return;
        }
        b.ties++;
        if (key < b.key) {
            b.key = key;
            b.cluster = c;
        }
    });

    std::vector<Addition> added;
    tied = 0;
    for (u32 x = 0; x < best.size(); x++)
        if (best[x].cluster != NONE && best[x].dist <= o.B) {
            added.push_back({x, best[x].cluster, best[x].dist});
            tied += best[x].ties > 1;
        }
    return added;
}

// Original rows, except singleton clusters whose only member has joined another cluster,
// followed by the additions.
void write_clustering(const std::string& path, const NodeTable& nodes,
                      const std::vector<Addition>& added) {
    std::vector<bool> joined(nodes.node_id.size(), false);
    for (const Addition& a : added) joined[a.node] = true;

    Output out(path);
    fprintf(out.f, "node_id,cluster_id\n");
    for (u32 v = 0; v < joined.size(); v++) {
        const u32 c = nodes.raw_cluster[v];
        if (c == NONE || (nodes.core_cluster(v) == NONE && joined[v])) continue;
        fprintf(out.f, "%ld,%ld\n", long(nodes.node_id[v]), long(nodes.cluster_id[c]));
    }
    for (const Addition& a : added)
        fprintf(out.f, "%ld,%ld\n", long(nodes.node_id[a.node]), long(nodes.cluster_id[a.cluster]));
    out.done();
}

void write_additions(const std::string& path, const NodeTable& nodes,
                     const std::vector<Addition>& added) {
    Output out(path);
    fprintf(out.f, "node_id,cluster_id,distance\n");
    for (const Addition& a : added)
        fprintf(out.f, "%ld,%ld,%.17g\n", long(nodes.node_id[a.node]),
                long(nodes.cluster_id[a.cluster]), a.dist);
    out.done();
}

void report(const AssignOptions& o, const NodeTable& nodes, const std::vector<Addition>& added,
            size_t tied) {
    const size_t n = nodes.node_id.size();
    size_t covered = 0, distinct = 0, newly = 0;
    for (u32 v = 0; v < n; v++) covered += nodes.core_cluster(v) != NONE;
    std::vector<bool> joined(n, false);
    for (const Addition& a : added) {
        if (joined[a.node]) continue;
        joined[a.node] = true;
        distinct++;
        newly += nodes.core_cluster(a.node) == NONE;
    }

    const double pct = n ? 100.0 / double(n) : 0;
    fprintf(stderr, "%s, %s <= %g\n", o.overlap ? "overlap" : "disjoint", o.stat.c_str(), o.B);
    fprintf(stderr, "  memberships added: %zu (%zu nodes, %zu previously unclustered)\n",
            added.size(), distinct, newly);
    fprintf(stderr, "  node coverage: %.2f%% -> %.2f%%\n", pct * double(covered),
            pct * double(covered + newly));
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
        const PairStats s = load_pairs(stats_dir, scope, nodes);
        for_each_pair(s, [&](u32 x, u32 c, u32 h) {
            const u64 first = s.hist_off[h], end = s.hist_off[h + 1];
            fprintf(out.f, "%ld,%ld,%u,", long(nodes.node_id[x]), long(nodes.cluster_id[c]),
                    s.hist[first]);
            for (u64 i = first + 1; i < end; i++)
                fprintf(out.f, i == first + 1 ? "%u" : " %u", s.hist[i]);
            fputc('\n', out.f);
        });
    }
    if (!any) throw Error("no distances stored in " + stats_dir);
    out.done();
}
