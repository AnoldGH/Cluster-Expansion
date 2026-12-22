// Binary files in the statistics directory. Each is a Header followed by arrays, and each
// array is its length (u64) followed by its elements in native byte order.
#include "store.hpp"

#include <sys/stat.h>
#include <unistd.h>

#include <cstdio>
#include <filesystem>

namespace {

// The first 8 bytes of every file. Change the number at the end if the format changes.
constexpr u64 MAGIC = 0x3153544154534143ULL;  // "CASTATS1"

struct Header {
    u64 magic;
    u64 graph_hash, clustering_hash;  // identify the input files
    u64 num_arrays;                   // for information; not checked when reading
};

// Writes one file. Usage: construct, call array() for each array, then commit().
//
// The data goes to a temporary file, which commit() renames to the final name. If the program
// stops before that, the final name never refers to an incomplete file.
struct Writer {
    std::string path;  // final name
    std::string tmp;   // temporary name
    FILE* f;           // null once committed
    Writer(const std::string& p, const NodeTable& nodes, u64 num_arrays)
        : path(p), tmp(p + ".tmp." + std::to_string(getpid())), f(fopen(tmp.c_str(), "wb")) {
        if (!f) throw Error("cannot write " + tmp);
        Header header{MAGIC, nodes.graph_hash, nodes.clustering_hash, num_arrays};
        bytes(&header, sizeof header);
    }
    // Deletes the temporary file if commit() was not reached.
    ~Writer() {
        if (f) {
            fclose(f);
            std::error_code ignored;
            std::filesystem::remove(tmp, ignored);
        }
    }
    // Writes n bytes starting at p.
    void bytes(const void* p, size_t n) {
        if (n && fwrite(p, 1, n, f) != n) throw Error("write failed (disk full?): " + tmp);
    }
    // Writes the length of v, then its elements.
    template <class T>
    void array(const std::vector<T>& v) {
        u64 n = v.size();
        bytes(&n, sizeof n);
        bytes(v.data(), n * sizeof(T));
    }
    // Finishes the file and gives it its final name.
    void commit() {
        int rc = fclose(f);
        f = nullptr;
        std::error_code error;
        if (rc == 0) std::filesystem::rename(tmp, path, error);
        if (rc != 0 || error) {
            std::error_code ignored;
            std::filesystem::remove(tmp, ignored);
            throw Error("cannot finish writing " + path);
        }
    }
};

// Reads one file. The arrays must be read in the order in which they were written.
//
// Every size is compared with what is left of the file before it is used, so a damaged file
// gives an error message instead of a crash.
struct Reader {
    std::string path;
    FILE* f;
    u64 left = 0;  // bytes not read yet
    Header header;
    explicit Reader(const std::string& p) : path(p), f(fopen(p.c_str(), "rb")) {
        if (!f) throw Error("cannot open " + p);
        struct stat st;
        fstat(fileno(f), &st);
        left = st.st_size;
        bytes(&header, sizeof header);
        if (header.magic != MAGIC) throw Error("not a statistics file: " + p);
    }
    ~Reader() { fclose(f); }
    // Reads n bytes into the memory at p.
    void bytes(void* p, size_t n) {
        if (n > left || (n && fread(p, 1, n, f) != n)) throw Error("truncated file: " + path);
        left -= n;
    }
    // Reads a length and that many elements into v.
    template <class T>
    void array(std::vector<T>& v) {
        u64 n;
        bytes(&n, sizeof n);
        if (n > left / sizeof(T)) throw Error("truncated file: " + path);
        v.resize(n);
        bytes(v.data(), n * sizeof(T));
    }
};

}  // namespace

std::string nodes_path(const std::string& dir) { return (std::filesystem::path(dir) / "nodes.bin").string(); }
std::string pairs_path(const std::string& dir, Scope scope) {
    return (std::filesystem::path(dir) / (scope_name(scope) + ".bin")).string();
}

bool peek_hashes(const std::string& path, u64& graph_hash, u64& clustering_hash) {
    if (!std::filesystem::exists(path)) return false;
    Reader file(path);
    graph_hash = file.header.graph_hash;
    clustering_hash = file.header.clustering_hash;
    return true;
}

void save_nodes(const std::string& dir, const NodeTable& nodes) {
    Writer file(nodes_path(dir), nodes, 4);
    file.array(nodes.node_id);
    file.array(nodes.cluster_id);
    file.array(nodes.raw_cluster);
    file.array(nodes.cluster_size);
    file.commit();
}

NodeTable load_nodes(const std::string& dir) {
    if (!std::filesystem::exists(nodes_path(dir)))
        throw Error("no statistics in " + dir + "; run 'cluster_augment dist' first");
    Reader file(nodes_path(dir));
    NodeTable nodes;
    nodes.graph_hash = file.header.graph_hash;
    nodes.clustering_hash = file.header.clustering_hash;
    file.array(nodes.node_id);
    file.array(nodes.cluster_id);
    file.array(nodes.raw_cluster);
    file.array(nodes.cluster_size);
    return nodes;
}

void save_pairs(const std::string& dir, Scope scope, const NodeTable& nodes,
                const PairStats& stats) {
    Writer file(pairs_path(dir, scope), nodes, 5);
    file.array(stats.cluster_off);
    file.array(stats.node);
    file.array(stats.hist_index);
    file.array(stats.hist_off);
    file.array(stats.hist);
    file.commit();
}

PairStats load_pairs(const std::string& dir, Scope scope, const NodeTable& nodes) {
    const std::string path = pairs_path(dir, scope);
    if (!std::filesystem::exists(path))
        throw Error("distances for " + scope_name(scope) + " nodes are missing from " + dir +
                    "; run 'cluster_augment dist' with --scope " + scope_name(scope) + " or all");
    Reader file(path);
    if (file.header.graph_hash != nodes.graph_hash ||
        file.header.clustering_hash != nodes.clustering_hash)
        throw Error(path + " was computed from different inputs than nodes.bin");
    PairStats stats;
    file.array(stats.cluster_off);
    file.array(stats.node);
    file.array(stats.hist_index);
    file.array(stats.hist_off);
    file.array(stats.hist);
    return stats;
}
