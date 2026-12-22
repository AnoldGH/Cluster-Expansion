// Stage 2: turn stored histograms into an augmented clustering.
#include <cmath>
#include <cstdio>
#include <limits>

#include "common.hpp"

namespace {

constexpr double INF = std::numeric_limits<double>::infinity();

struct Statistic {
    enum Kind { MEDIAN, MEAN, MAX, QUANTILE } kind;
    double q = 0;

    explicit Statistic(const std::string& name) {
        if (name == "median")
            kind = MEDIAN;
        else if (name == "mean")
            kind = MEAN;
        else if (name == "max")
            kind = MAX;
        else if (name.size() > 1 && name[0] == 'q') {
            kind = QUANTILE;
            char* end;
            q = strtod(name.c_str() + 1, &end);
            if (*end || !(q > 0 && q <= 1)) throw Error("quantile must be in (0, 1]: " + name);
        } else
            throw Error("unknown statistic '" + name + "' (median, mean, max, or q<fraction>)");
    }

    // h[0] counts unreachable members (distance infinity), h[d] members at distance d.
    double operator()(const u32* h, size_t len) const {
        u64 size = 0, sum = 0;
        for (size_t d = 0; d < len; d++) {
            size += h[d];
            sum += u64(d) * h[d];
        }
        auto kth = [&](u64 k) {  // k-th smallest distance, 1-based
            u64 seen = 0;
            for (size_t d = 1; d < len; d++)
                if ((seen += h[d]) >= k) return double(d);
            return INF;
        };
        switch (kind) {
            case MEDIAN: return (kth((size + 1) / 2) + kth(size / 2 + 1)) / 2;
            case MEAN: return h[0] ? INF : double(sum) / double(size);
            case MAX: return kth(size);
            case QUANTILE: {
                u64 k = u64(std::ceil(q * double(size) - 1e-9));
                return kth(k ? k : 1);
            }
        }
        return INF;
    }
};

u64 mix(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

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

struct Addition {
    u32 node, cluster;
    double dist;
};

}  // namespace

void run_assign(const AssignOptions& o) {
    const Statistic stat(o.stat);
    const NodeTable t = load_nodes(o.stats_dir);
    const size_t n = t.node_id.size();
    std::vector<Addition> added;
    size_t in_range = 0, tied = 0;

    // Calls f(node, cluster, distance) for each stored pair of one scope.
    auto for_pairs = [&](bool clustered, auto f) {
        const PairStats s = load_pairs(o.stats_dir, clustered, t);
        std::vector<double> value(s.hist_off.size() - 1);
        for (size_t h = 0; h < value.size(); h++)
            value[h] = stat(&s.hist[s.hist_off[h]], s.hist_off[h + 1] - s.hist_off[h]);
        for (u32 c = 0; c + 1 < s.cluster_off.size(); c++)
            for (u64 i = s.cluster_off[c]; i < s.cluster_off[c + 1]; i++)
                f(s.node[i], c, value[s.hist_index[i]]);
    };

    if (o.overlap) {
        for (bool clustered : {false, true}) {
            if (!(clustered ? o.clustered : o.unclustered)) continue;
            for_pairs(clustered, [&](u32 x, u32 c, double d) {
                if (d <= o.B && d < INF) added.push_back({x, c, d});
            });
        }
    } else {
        // Ties go to the cluster with the smallest hash of (seed, node, cluster): a uniform
        // choice that does not depend on B, so raising B only ever adds nodes.
        struct Best {
            double d = INF;
            u64 key = 0;
            u32 cluster = NONE, ties = 0;
        };
        std::vector<Best> best(n);
        for_pairs(false, [&](u32 x, u32 c, double d) {
            Best& b = best[x];
            if (d == INF || d > b.d) return;
            const u64 key =
                mix(mix(mix(o.seed) ^ u64(t.node_id[x])) ^ u64(t.cluster_id[c]));
            if (d < b.d)
                b = {d, key, c, 1};
            else {
                b.ties++;
                if (key < b.key) {
                    b.key = key;
                    b.cluster = c;
                }
            }
        });
        for (u32 x = 0; x < n; x++)
            if (best[x].d <= o.B && best[x].cluster != NONE) {
                added.push_back({x, best[x].cluster, best[x].d});
                in_range++;
                tied += best[x].ties > 1;
            }
    }

    std::vector<bool> joined(n, false);
    size_t covered = 0, newly = 0, distinct = 0;
    for (const Addition& a : added) {
        if (joined[a.node]) continue;
        joined[a.node] = true;
        distinct++;
        newly += t.core_cluster(a.node) == NONE;
    }

    // Original rows, except singleton clusters whose only member has joined another cluster.
    Output out(o.output);
    fprintf(out.f, "node_id,cluster_id\n");
    for (u32 v = 0; v < n; v++) {
        const bool core = t.core_cluster(v) != NONE;
        covered += core;
        if (core || (t.raw_cluster[v] != NONE && !joined[v]))
            fprintf(out.f, "%ld,%ld\n", long(t.node_id[v]), long(t.cluster_id[t.raw_cluster[v]]));
    }
    for (const Addition& a : added)
        fprintf(out.f, "%ld,%ld\n", long(t.node_id[a.node]), long(t.cluster_id[a.cluster]));
    out.done();

    if (!o.additions.empty()) {
        Output f(o.additions);
        fprintf(f.f, "node_id,cluster_id,distance\n");
        for (const Addition& a : added)
            fprintf(f.f, "%ld,%ld,%.17g\n", long(t.node_id[a.node]),
                    long(t.cluster_id[a.cluster]), a.dist);
        f.done();
    }

    const double pct = n ? 100.0 / double(n) : 0;
    fprintf(stderr, "%s, %s <= %g\n", o.overlap ? "overlap" : "disjoint", o.stat.c_str(), o.B);
    fprintf(stderr, "  memberships added: %zu (%zu nodes, %zu previously unclustered)\n",
            added.size(), distinct, newly);
    fprintf(stderr, "  node coverage: %.2f%% -> %.2f%%\n", pct * double(covered),
            pct * double(covered + newly));
    if (!o.overlap)
        fprintf(stderr, "  placed by random tie-break: %zu (%.1f%% of added nodes)\n", tied,
                in_range ? 100.0 * double(tied) / double(in_range) : 0.0);
}

void run_dump(const std::string& stats_dir, const std::string& output) {
    const NodeTable t = load_nodes(stats_dir);
    Output out(output);
    fprintf(out.f, "node_id,cluster_id,unreachable,histogram\n");
    bool any = false;
    for (bool clustered : {false, true}) {
        if (!file_exists(pairs_path(stats_dir, clustered))) continue;
        any = true;
        const PairStats s = load_pairs(stats_dir, clustered, t);
        for (u32 c = 0; c + 1 < s.cluster_off.size(); c++)
            for (u64 i = s.cluster_off[c]; i < s.cluster_off[c + 1]; i++) {
                const u32 h = s.hist_index[i];
                fprintf(out.f, "%ld,%ld,%u,", long(t.node_id[s.node[i]]), long(t.cluster_id[c]),
                        s.hist[s.hist_off[h]]);
                for (u64 j = s.hist_off[h] + 1; j < s.hist_off[h + 1]; j++)
                    fprintf(out.f, j == s.hist_off[h] + 1 ? "%u" : " %u", s.hist[j]);
                fputc('\n', out.f);
            }
    }
    if (!any) throw Error("no distances stored in " + stats_dir);
    out.done();
}
