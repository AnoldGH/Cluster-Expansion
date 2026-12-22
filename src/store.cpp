#include "store.hpp"

#include <sys/stat.h>
#include <unistd.h>

#include <cstdio>

namespace {

constexpr u64 MAGIC = 0x3153544154534143ULL;  // "CASTATS1"

struct Header {
    u64 magic, graph_hash, clustering_hash, arrays;
};

// Writes to a temporary file and renames it on success, so an interrupted run never
// leaves a truncated file that looks complete.
struct Writer {
    std::string path, tmp;
    FILE* f;
    Writer(const std::string& p, const NodeTable& t, u64 arrays)
        : path(p), tmp(p + ".tmp." + std::to_string(getpid())), f(fopen(tmp.c_str(), "wb")) {
        if (!f) throw Error("cannot write " + tmp);
        Header h{MAGIC, t.graph_hash, t.clustering_hash, arrays};
        raw(&h, sizeof h);
    }
    ~Writer() {
        if (f) {
            fclose(f);
            unlink(tmp.c_str());
        }
    }
    void raw(const void* p, size_t n) {
        if (n && fwrite(p, 1, n, f) != n) throw Error("write failed (disk full?): " + tmp);
    }
    template <class T>
    void array(const std::vector<T>& v) {
        u64 n = v.size();
        raw(&n, sizeof n);
        raw(v.data(), n * sizeof(T));
    }
    void commit() {
        int rc = fclose(f);
        f = nullptr;
        if (rc != 0 || rename(tmp.c_str(), path.c_str()) != 0) {
            unlink(tmp.c_str());
            throw Error("cannot finish writing " + path);
        }
    }
};

struct Reader {
    std::string path;
    FILE* f;
    u64 left = 0;
    Header h;
    explicit Reader(const std::string& p) : path(p), f(fopen(p.c_str(), "rb")) {
        if (!f) throw Error("cannot open " + p);
        struct stat st;
        fstat(fileno(f), &st);
        left = st.st_size;
        raw(&h, sizeof h);
        if (h.magic != MAGIC) throw Error("not a statistics file: " + p);
    }
    ~Reader() { fclose(f); }
    void raw(void* p, size_t n) {
        if (n > left || (n && fread(p, 1, n, f) != n)) throw Error("truncated file: " + path);
        left -= n;
    }
    template <class T>
    void array(std::vector<T>& v) {
        u64 n;
        raw(&n, sizeof n);
        if (n > left / sizeof(T)) throw Error("truncated file: " + path);
        v.resize(n);
        raw(v.data(), n * sizeof(T));
    }
};

}  // namespace

std::string nodes_path(const std::string& dir) { return dir + "/nodes.bin"; }
std::string pairs_path(const std::string& dir, bool clustered) {
    return dir + (clustered ? "/clustered.bin" : "/unclustered.bin");
}
bool file_exists(const std::string& path) { return access(path.c_str(), F_OK) == 0; }

bool peek_hashes(const std::string& path, u64& graph_hash, u64& clustering_hash) {
    if (!file_exists(path)) return false;
    Reader r(path);
    graph_hash = r.h.graph_hash;
    clustering_hash = r.h.clustering_hash;
    return true;
}

void save_nodes(const std::string& dir, const NodeTable& t) {
    Writer w(nodes_path(dir), t, 4);
    w.array(t.node_id);
    w.array(t.cluster_id);
    w.array(t.raw_cluster);
    w.array(t.cluster_size);
    w.commit();
}

NodeTable load_nodes(const std::string& dir) {
    if (!file_exists(nodes_path(dir)))
        throw Error("no statistics in " + dir + "; run 'cluster_augment dist' first");
    Reader r(nodes_path(dir));
    NodeTable t;
    t.graph_hash = r.h.graph_hash;
    t.clustering_hash = r.h.clustering_hash;
    r.array(t.node_id);
    r.array(t.cluster_id);
    r.array(t.raw_cluster);
    r.array(t.cluster_size);
    return t;
}

void save_pairs(const std::string& dir, bool clustered, const NodeTable& t, const PairStats& s) {
    Writer w(pairs_path(dir, clustered), t, 5);
    w.array(s.cluster_off);
    w.array(s.node);
    w.array(s.hist_index);
    w.array(s.hist_off);
    w.array(s.hist);
    w.commit();
}

PairStats load_pairs(const std::string& dir, bool clustered, const NodeTable& t) {
    const std::string path = pairs_path(dir, clustered);
    const std::string scope = clustered ? "clustered" : "unclustered";
    if (!file_exists(path))
        throw Error("distances for " + scope + " nodes are missing from " + dir +
                    "; run 'cluster_augment dist' with --scope " + scope + " or all");
    Reader r(path);
    if (r.h.graph_hash != t.graph_hash || r.h.clustering_hash != t.clustering_hash)
        throw Error(path + " was computed from different inputs than nodes.bin");
    PairStats s;
    r.array(s.cluster_off);
    r.array(s.node);
    r.array(s.hist_index);
    r.array(s.hist_off);
    r.array(s.hist);
    return s;
}
