// Command line: parses and checks options, then calls a subcommand.
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <string>

#include "assign.hpp"
#include "dist.hpp"
#include "scope.hpp"
#include "types.hpp"

static const char* USAGE =
    R"(Augment a disjoint clustering using distances inside each cluster.

cluster_augment dist --edgelist FILE --clustering FILE --stats-dir DIR
    [--scope unclustered|clustered|all]  candidate nodes (default all)
    [--threads N]      default: all available
    [--mem-gb X]       limit on BFS working memory for large clusters (default 16);
                       the network and results are extra
    [--force]          recompute, replacing what is in DIR

cluster_augment assign --stats-dir DIR --mode disjoint|overlap --B X --output FILE
    [--stat median|mean|max|qF]  summary of the distances; q0.9 = 90th percentile
    [--candidates unclustered|clustered|all]  overlap mode only (default all)
    [--seed N]         for random tie-breaking in disjoint mode (default 0)
    [--additions FILE] also list only the added memberships, with distances

cluster_augment dump --stats-dir DIR --output FILE
    write the stored histograms as CSV
)";

namespace {

class Args {
    std::map<std::string, std::string> v;

public:
    Args(int argc, char** argv, const std::set<std::string>& allowed) {
        for (int i = 2; i < argc; i++) {
            std::string a = argv[i];
            if (a.rfind("--", 0) != 0 || !allowed.count(a.substr(2)))
                throw Error("unknown argument " + a);
            a = a.substr(2);
            if (a == "force")
                v[a] = "1";
            else if (++i < argc)
                v[a] = argv[i];
            else
                throw Error("--" + a + " needs a value");
        }
    }
    bool has(const std::string& k) const { return v.count(k); }
    std::string get(const std::string& k) const {
        auto it = v.find(k);
        if (it == v.end() || it->second.empty()) throw Error("--" + k + " is required");
        return it->second;
    }
    std::string get(const std::string& k, const std::string& def) const {
        return has(k) ? get(k) : def;
    }
    double number(const std::string& k) const {
        size_t used = 0;
        double x = NAN;
        try {
            x = std::stod(get(k), &used);
        } catch (const std::logic_error&) {
        }
        if (std::isnan(x) || used != get(k).size()) throw Error("--" + k + " must be a number");
        return x;
    }
    u64 integer(const std::string& k) const {
        const std::string s = get(k);
        if (s.size() > 18 || s.find_first_not_of("0123456789") != std::string::npos)
            throw Error("--" + k + " must be a non-negative integer");
        return std::stoull(s);
    }
    ScopeSet scopes(const std::string& k) const {
        const std::string s = get(k, "all");
        if (s != "all" && s != "unclustered" && s != "clustered")
            throw Error("--" + k + " must be unclustered, clustered or all");
        return {s != "clustered", s != "unclustered"};
    }
};

}  // namespace

int main(int argc, char** argv) {
    const std::string cmd = argc > 1 ? argv[1] : "";
    if (cmd == "-h" || cmd == "--help") {
        fputs(USAGE, stdout);
        return 0;
    }
    try {
        if (cmd == "dist") {
            Args a(argc, argv,
                   {"edgelist", "clustering", "stats-dir", "scope", "threads", "mem-gb", "force"});
            DistOptions o;
            o.edgelist = a.get("edgelist");
            o.clustering = a.get("clustering");
            o.stats_dir = a.get("stats-dir");
            o.scopes = a.scopes("scope");
            if (a.has("threads")) {
                const u64 n = a.integer("threads");
                if (n < 1 || n > 4096) throw Error("--threads must be between 1 and 4096");
                o.threads = int(n);
            }
            if (a.has("mem-gb")) o.mem_gb = a.number("mem-gb");
            if (!(o.mem_gb > 0)) throw Error("--mem-gb must be positive");
            o.force = a.has("force");
            run_dist(o);
        } else if (cmd == "assign") {
            Args a(argc, argv,
                   {"stats-dir", "mode", "B", "output", "stat", "candidates", "seed", "additions"});
            AssignOptions o;
            o.stats_dir = a.get("stats-dir");
            o.output = a.get("output");
            const std::string mode = a.get("mode");
            if (mode != "disjoint" && mode != "overlap")
                throw Error("--mode must be disjoint or overlap");
            o.overlap = mode == "overlap";
            if (!o.overlap && a.has("candidates"))
                throw Error("--candidates applies to overlap mode only");
            o.candidates = a.scopes("candidates");
            o.B = a.number("B");
            o.stat = a.get("stat", "median");
            if (a.has("seed")) o.seed = a.integer("seed");
            o.additions = a.get("additions", "");
            run_assign(o);
        } else if (cmd == "dump") {
            Args a(argc, argv, {"stats-dir", "output"});
            run_dump(a.get("stats-dir"), a.get("output"));
        } else {
            fputs(USAGE, stderr);
            return 2;
        }
    } catch (const std::exception& e) {
        fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
