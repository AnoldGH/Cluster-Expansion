// HDF5 schema and Python examples are in docs/cache.md.
#include "io/cache.hpp"
#include <H5Cpp.h>
#include <algorithm>
#include <filesystem>
#include <unistd.h>

namespace {
namespace fs = std::filesystem;
constexpr u64 SCHEMA = 1;

std::string cache_path(const std::string& dir) {
    return (fs::path(dir) / "statistics.h5").string();
}

// HDF5 C++ exceptions do not derive from std::exception.
template <class Operation>
void with_file(const std::string& path, unsigned flags, Operation operation) {
    try {
        H5::H5File file(path, flags);
        operation(file);
        file.close();
    } catch (const H5::Exception& e) {
        throw Error(path + ": " + e.getDetailMsg());
    }
}

const H5::PredType& type_of(u32) { return H5::PredType::NATIVE_UINT32; }
const H5::PredType& type_of(u64) { return H5::PredType::NATIVE_UINT64; }
const H5::PredType& type_of(i64) { return H5::PredType::NATIVE_INT64; }

void attribute(H5::H5File& file, const char* name, u64 value) {
    auto attr = file.createAttribute(name, type_of(value), H5::DataSpace(H5S_SCALAR));
    attr.write(type_of(value), &value);
}

u64 attribute(H5::H5File& file, const char* name) {
    auto attr = file.openAttribute(name);
    if (attr.getSpace().getSimpleExtentNpoints() != 1) throw Error("invalid cache attribute");
    u64 value = 0;
    attr.read(type_of(value), &value);
    return value;
}

template <class T>
void write(H5::Group& group, const char* name, const std::vector<T>& values) {
    hsize_t size = values.size();
    auto dataset = group.createDataSet(name, type_of(T{}), H5::DataSpace(1, &size));
    if (size) dataset.write(values.data(), type_of(T{}));
}

template <class T>
void read(H5::Group& group, const char* name, std::vector<T>& values) {
    auto dataset = group.openDataSet(name);
    auto space = dataset.getSpace();
    if (space.getSimpleExtentNdims() != 1) throw Error(std::string("expected a vector: ") + name);
    hsize_t size;
    space.getSimpleExtentDims(&size);
    values.resize(size);
    if (size) dataset.read(values.data(), type_of(T{}));
}

bool matches(H5::H5File& file, const NodeTable& nodes) {
    return attribute(file, "schema_version") == SCHEMA &&
           attribute(file, "edgelist_xxh3") == nodes.graph_hash &&
           attribute(file, "clustering_xxh3") == nodes.clustering_hash;
}

bool valid_offsets(const std::vector<u64>& offsets, size_t end) {
    return !offsets.empty() && offsets.front() == 0 && offsets.back() == end &&
           std::is_sorted(offsets.begin(), offsets.end());
}
}  // namespace

ScopeSet cached_scopes(const std::string& dir, const NodeTable& nodes, bool force) {
    ScopeSet result{false, false};
    const auto path = cache_path(dir);
    if (!fs::exists(path)) return result;
    with_file(path, H5F_ACC_RDONLY, [&](H5::H5File& file) {
        if (!matches(file, nodes)) {
            if (!force) throw Error(path + " holds a different network, clustering or schema; "
                                    "use another --stats-dir or --force");
            return;
        }
        result = {file.exists("unclustered"), file.exists("clustered")};
    });
    return result;
}

CacheWriter::CacheWriter(const std::string& dir)
    : path(cache_path(dir)), temporary(path + ".tmp." + std::to_string(getpid())) {}

CacheWriter::~CacheWriter() {
    std::error_code ignored;
    if (!temporary.empty()) fs::remove(temporary, ignored);
}

void CacheWriter::write_nodes(const NodeTable& nodes, ScopeSet keep) {
    with_file(temporary, H5F_ACC_TRUNC, [&](H5::H5File& file) {
        attribute(file, "schema_version", SCHEMA);
        attribute(file, "edgelist_xxh3", nodes.graph_hash);
        attribute(file, "clustering_xxh3", nodes.clustering_hash);
        auto group = file.createGroup("nodes");
        write(group, "node_id", nodes.node_id);
        write(group, "cluster_id", nodes.cluster_id);
        write(group, "raw_cluster", nodes.raw_cluster);
        write(group, "cluster_size", nodes.cluster_size);
        if (keep.empty()) return;
        with_file(path, H5F_ACC_RDONLY, [&](H5::H5File& old) {
            if (!matches(old, nodes)) throw Error("cache changed during computation");
            for (Scope scope : ALL_SCOPES) {
                if (!keep.has(scope)) continue;
                const auto name = scope_name(scope);
                if (H5Ocopy(old.getId(), name.c_str(), file.getId(), name.c_str(),
                            H5P_DEFAULT, H5P_DEFAULT) < 0)
                    throw Error("cannot copy cached scope " + name);
            }
        });
    });
}

void CacheWriter::write_pairs(Scope scope, const PairStats& stats) {
    with_file(temporary, H5F_ACC_RDWR, [&](H5::H5File& file) {
        auto group = file.createGroup(scope_name(scope));
        write(group, "cluster_off", stats.cluster_off);
        write(group, "node", stats.node);
        write(group, "hist_index", stats.hist_index);
        write(group, "hist_off", stats.hist_off);
        write(group, "hist", stats.hist);
    });
}

void CacheWriter::commit() {
    fs::rename(temporary, path);
    temporary.clear();
}

NodeTable load_nodes(const std::string& dir) {
    const auto path = cache_path(dir);
    if (!fs::exists(path)) throw Error("no statistics in " + dir + "; run 'cluster_augment dist' first");
    NodeTable nodes;
    with_file(path, H5F_ACC_RDONLY, [&](H5::H5File& file) {
        if (attribute(file, "schema_version") != SCHEMA) throw Error("unsupported cache schema");
        nodes.graph_hash = attribute(file, "edgelist_xxh3");
        nodes.clustering_hash = attribute(file, "clustering_xxh3");
        auto group = file.openGroup("nodes");
        read(group, "node_id", nodes.node_id);
        read(group, "cluster_id", nodes.cluster_id);
        read(group, "raw_cluster", nodes.raw_cluster);
        read(group, "cluster_size", nodes.cluster_size);
    });
    if (nodes.node_id.size() != nodes.raw_cluster.size() ||
        nodes.cluster_id.size() != nodes.cluster_size.size()) throw Error("invalid node table");
    for (u32 c : nodes.raw_cluster)
        if (c != NONE && c >= nodes.cluster_id.size()) throw Error("invalid cluster index");
    return nodes;
}

PairStats load_pairs(const std::string& dir, Scope scope, const NodeTable& nodes) {
    PairStats stats;
    const auto name = scope_name(scope);
    with_file(cache_path(dir), H5F_ACC_RDONLY, [&](H5::H5File& file) {
        if (!matches(file, nodes)) throw Error("cache changed while reading " + dir);
        if (!file.exists(name))
            throw Error("distances for " + name + " nodes are missing from " + dir +
                        "; run 'cluster_augment dist' with --scope " + name + " or all");
        auto group = file.openGroup(name);
        read(group, "cluster_off", stats.cluster_off);
        read(group, "node", stats.node);
        read(group, "hist_index", stats.hist_index);
        read(group, "hist_off", stats.hist_off);
        read(group, "hist", stats.hist);
    });
    if (stats.cluster_off.size() != nodes.cluster_id.size() + 1 ||
        !valid_offsets(stats.cluster_off, stats.node.size()) ||
        !valid_offsets(stats.hist_off, stats.hist.size()) ||
        std::adjacent_find(stats.hist_off.begin(), stats.hist_off.end()) != stats.hist_off.end() ||
        stats.node.size() != stats.hist_index.size()) throw Error("invalid pair table");
    for (size_t i = 0; i < stats.node.size(); ++i)
        if (stats.node[i] >= nodes.node_id.size() || stats.hist_index[i] >= stats.histogram_count())
            throw Error("invalid candidate or histogram index");
    return stats;
}
