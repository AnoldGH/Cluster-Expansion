#include <CLI11.hpp>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <string>

#include "cli/assign_command.hpp"
#include "cli/dist_command.hpp"

namespace {

void add_scope(CLI::App& command, const char* name, ScopeSet& target, const char* description) {
    command.add_option_function<std::string>(name, [&target](const std::string& value) {
        target = {value != "clustered", value != "unclustered"};
    }, description)->check(CLI::IsMember({"all", "clustered", "unclustered"}))->default_str("all");
}

// Keep decimal interpretation for zero-padded values and reject negative seeds.
template <class T>
void add_integer(CLI::App& command, const char* name, T& target, const char* description) {
    command.add_option_function<std::string>(name, [name, &target](const std::string& value) {
        const auto end = value.data() + value.size();
        const auto parsed = std::from_chars(value.data(), end, target);
        if (parsed.ec != std::errc{} || parsed.ptr != end || value.front() == '-')
            throw CLI::ValidationError(name, "expected a non-negative decimal integer");
    }, description)->type_name("INT");
}

}  // namespace

int main(int argc, char** argv) {
    CLI::App app{"Augment a disjoint clustering using distances inside each cluster."};
    app.require_subcommand(1);
    app.set_help_all_flag("--help-all", "Show options for all commands");

    DistOptions d;
    auto* dist = app.add_subcommand("dist", "Compute and cache distance histograms");
    dist->add_option("--edgelist", d.edgelist, "Network edges")->required()->check(CLI::ExistingFile);
    dist->add_option("--clustering", d.clustering, "Input memberships")->required()->check(CLI::ExistingFile);
    dist->add_option("--stats-dir", d.stats_dir, "Cache directory")->required();
    add_scope(*dist, "--scope", d.scopes, "Candidates to compute");
    add_integer(*dist, "--threads", d.threads, "Worker count, 1 to 4096 (default all available)");
    dist->add_option("--mem-gb", d.mem_gb, "BFS working memory in GB, excluding graph and results")
        ->capture_default_str();
    dist->add_flag("--force", d.force, "Recompute cached distances");

    AssignOptions a;
    std::string mode;
    auto* assign = app.add_subcommand("assign", "Add memberships using cached distances");
    assign->add_option("--stats-dir", a.stats_dir, "Cache directory")->required();
    assign->add_option("--mode", mode, "Assignment policy")->required()
        ->check(CLI::IsMember({"disjoint", "overlap"}));
    assign->add_option("--B", a.B, "Inclusive distance threshold")->required();
    assign->add_option("--output", a.output, "Augmented clustering CSV")->required();
    assign->add_option("--stat", a.stat, "median, mean, max or qF (e.g. q0.9)")
        ->capture_default_str();
    add_scope(*assign, "--candidates", a.candidates, "Candidates to add (overlap only)");
    add_integer(*assign, "--seed", a.seed, "Disjoint tie-breaking seed (default 0)");
    assign->add_option("--additions", a.additions, "CSV of new memberships and distances");

    std::string directory, output;
    auto* dump = app.add_subcommand("dump", "Write cached histograms as CSV");
    dump->add_option("--stats-dir", directory, "Cache directory")->required();
    dump->add_option("--output", output, "Histogram CSV")->required();

    try {
        app.parse(argc, argv);
        if (*dist) {
            if (dist->count("--threads") && (d.threads < 1 || d.threads > 4096))
                throw Error("--threads must be between 1 and 4096");
            if (!(d.mem_gb > 0)) throw Error("--mem-gb must be positive");
            run_dist(d);
        } else if (*assign) {
            a.overlap = mode == "overlap";
            if (!a.overlap && assign->count("--candidates"))
                throw Error("--candidates applies to overlap mode only");
            if (std::isnan(a.B)) throw Error("--B must be a number");
            run_assign(a);
        } else {
            run_dump(directory, output);
        }
    } catch (const CLI::ParseError& e) {
        return app.exit(e);
    } catch (const std::exception& e) {
        fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
