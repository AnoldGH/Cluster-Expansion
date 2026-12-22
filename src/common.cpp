#include "common.hpp"

#include <fcntl.h>
#include <omp.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>

double now_seconds() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

// ---------- text input ----------

namespace {

struct MappedFile {
    const char* data = nullptr;
    size_t size = 0;
    explicit MappedFile(const std::string& path) {
        int fd = open(path.c_str(), O_RDONLY);
        if (fd < 0) throw Error("cannot open " + path);
        struct stat st;
        if (fstat(fd, &st) != 0 || !S_ISREG(st.st_mode)) {
            close(fd);
            throw Error("not a regular file: " + path);
        }
        size = st.st_size;
        if (size) {
            void* p = mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0);
            if (p == MAP_FAILED) {
                close(fd);
                throw Error("cannot map " + path);
            }
            data = static_cast<const char*>(p);
        }
        close(fd);
    }
    ~MappedFile() {
        if (data) munmap(const_cast<char*>(data), size);
    }
    MappedFile(const MappedFile&) = delete;
    MappedFile& operator=(const MappedFile&) = delete;
};

u64 mix(u64 x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Hash in fixed-size blocks so the result does not depend on the thread count.
u64 hash_bytes(const char* p, size_t n) {
    const size_t block = size_t(1) << 24;
    const size_t blocks = (n + block - 1) / block;
    std::vector<u64> part(blocks);
#pragma omp parallel for schedule(dynamic)
    for (size_t b = 0; b < blocks; b++) {
        const char* q = p + b * block;
        size_t len = std::min(block, n - b * block);
        u64 h = 0x9e3779b97f4a7c15ULL;
        for (; len >= 8; q += 8, len -= 8) {
            u64 w;
            memcpy(&w, q, 8);
            h = (h ^ w) * 0x9fb21c651e98df25ULL;
            h ^= h >> 32;
        }
        u64 w = 0;
        memcpy(&w, q, len);
        part[b] = mix(h ^ w);
    }
    u64 h = mix(n + 1);
    for (u64 x : part) h = mix(h ^ x) + 0x9e3779b97f4a7c15ULL;
    return h;
}

bool is_sep(char c) { return c == ',' || c == '\t' || c == ' ' || c == ';'; }

bool parse_int(const char*& p, const char* e, i64& out) {
    bool neg = false;
    if (p < e && *p == '-') {
        neg = true;
        p++;
    }
    const char* start = p;
    u64 v = 0;
    while (p < e && *p >= '0' && *p <= '9') v = v * 10 + u64(*p++ - '0');
    if (p == start || p - start > 18) return false;
    out = neg ? -i64(v) : i64(v);
    return true;
}

// Returns 1 for a parsed pair, 0 for a line to skip, -1 for a malformed line.
int parse_line(const char* p, const char* e, IdPair& out) {
    while (e > p && (e[-1] == '\r' || e[-1] == ' ')) e--;
    while (p < e && *p == ' ') p++;
    if (p == e || *p == '#') return 0;
    if (!parse_int(p, e, out.a) || p == e || !is_sep(*p)) return -1;
    while (p < e && is_sep(*p)) p++;
    if (!parse_int(p, e, out.b) || (p < e && !is_sep(*p))) return -1;
    return 1;
}

const char* line_end(const char* p, const char* e) {
    const void* q = memchr(p, '\n', e - p);
    return q ? static_cast<const char*>(q) : e;
}

}  // namespace

std::vector<IdPair> read_pairs(const std::string& path, bool is_clustering, u64& hash) {
    MappedFile f(path);
    hash = hash_bytes(f.data, f.size);
    const char* p = f.data;
    const char* end = f.data + f.size;

    // A first line that is not numeric is the header.
    if (p < end) {
        const char* e = line_end(p, end);
        IdPair unused;
        if (parse_line(p, e, unused) < 0) {
            std::string header(p, e);
            if (!std::isalpha((unsigned char)header[0]) && header[0] != '"')
                throw Error(path + ": cannot parse first line: " + header.substr(0, 100));
            if (is_clustering) {
                size_t c = header.find("cluster"), n = header.find("node");
                if (c != std::string::npos && n != std::string::npos && c < n)
                    throw Error(path + ": expected node_id before cluster_id");
            }
            p = e < end ? e + 1 : end;
        }
    }

    const int chunks = std::max(1, omp_get_max_threads() * 4);
    std::vector<const char*> cut(chunks + 1, end);
    cut[0] = p;
    for (int i = 1; i < chunks; i++) {
        const char* q = std::max(cut[i - 1], p + (end - p) / chunks * i);
        if (q > p && q < end && q[-1] != '\n') {
            q = line_end(q, end);
            if (q < end) q++;
        }
        cut[i] = q;
    }
    std::vector<std::vector<IdPair>> part(chunks);
    std::string bad;
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < chunks; i++) {
        for (const char* q = cut[i]; q < cut[i + 1];) {
            const char* e = line_end(q, cut[i + 1]);
            IdPair r;
            int k = parse_line(q, e, r);
            if (k > 0) part[i].push_back(r);
            if (k < 0) {
#pragma omp critical
                if (bad.empty()) bad = std::string(q, std::min<size_t>(e - q, 100));
                break;
            }
            q = e + 1;
        }
    }
    if (!bad.empty()) throw Error(path + ": expected two integer columns, got: " + bad);

    std::vector<size_t> at(chunks + 1, 0);
    for (int i = 0; i < chunks; i++) at[i + 1] = at[i] + part[i].size();
    std::vector<IdPair> out(at[chunks]);
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < chunks; i++) {
        std::copy(part[i].begin(), part[i].end(), out.begin() + at[i]);
        std::vector<IdPair>().swap(part[i]);
    }
    return out;
}

// ---------- network + clustering ----------

namespace {

// Maps original node ids to ranks: a direct table when ids are dense, else binary search.
struct IdMap {
    i64 lo = 0;
    std::vector<u32> table;
    const std::vector<i64>* ids = nullptr;
    u32 operator()(i64 x) const {
        if (!table.empty()) return table[x - lo];
        return u32(std::lower_bound(ids->begin(), ids->end(), x) - ids->begin());
    }
};

IdMap collect_ids(const std::vector<IdPair>& edges, const std::vector<IdPair>& membership,
                  std::vector<i64>& ids) {
    IdMap map;
    map.ids = &ids;
    if (edges.empty() && membership.empty()) return map;
    i64 lo = INT64_MAX, hi = INT64_MIN;
#pragma omp parallel for reduction(min : lo) reduction(max : hi)
    for (size_t i = 0; i < edges.size(); i++) {
        lo = std::min({lo, edges[i].a, edges[i].b});
        hi = std::max({hi, edges[i].a, edges[i].b});
    }
    for (auto& m : membership) {
        lo = std::min(lo, m.a);
        hi = std::max(hi, m.a);
    }
    const u64 span = u64(hi) - u64(lo) + 1;
    if (span <= 8 * (edges.size() + membership.size()) + 1000000) {
        map.lo = lo;
        std::vector<u32>& t = map.table;
        t.assign(span, 0);
#pragma omp parallel for
        for (size_t i = 0; i < edges.size(); i++) {
            __atomic_store_n(&t[edges[i].a - lo], 1u, __ATOMIC_RELAXED);
            __atomic_store_n(&t[edges[i].b - lo], 1u, __ATOMIC_RELAXED);
        }
        for (auto& m : membership) t[m.a - lo] = 1;
        for (u64 i = 0; i < span; i++)
            if (t[i]) {
                t[i] = u32(ids.size());
                ids.push_back(lo + i64(i));
            }
    } else {
        ids.reserve(2 * edges.size() + membership.size());
        for (auto& e : edges) {
            ids.push_back(e.a);
            ids.push_back(e.b);
        }
        for (auto& m : membership) ids.push_back(m.a);
        par_sort(ids.begin(), ids.end(), omp_get_max_threads());
        ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
        ids.shrink_to_fit();
    }
    if (ids.size() >= NONE) throw Error("too many nodes (limit 2^32 - 2)");
    return map;
}

}  // namespace

void build(std::vector<IdPair>&& edges, const std::vector<IdPair>& membership, NodeTable& t,
           Graph& g) {
    const IdMap map = collect_ids(edges, membership, t.node_id);
    const size_t n = t.node_id.size();

    for (auto& m : membership) t.cluster_id.push_back(m.b);
    std::sort(t.cluster_id.begin(), t.cluster_id.end());
    t.cluster_id.erase(std::unique(t.cluster_id.begin(), t.cluster_id.end()), t.cluster_id.end());
    t.raw_cluster.assign(n, NONE);
    t.cluster_size.assign(t.cluster_id.size(), 0);
    for (auto& m : membership) {
        u32 v = map(m.a);
        u32 c = u32(std::lower_bound(t.cluster_id.begin(), t.cluster_id.end(), m.b) -
                    t.cluster_id.begin());
        if (t.raw_cluster[v] == c) continue;  // repeated row
        if (t.raw_cluster[v] != NONE)
            throw Error("input clustering is not disjoint: node " + std::to_string(m.a) +
                        " is in more than one cluster");
        t.raw_cluster[v] = c;
        t.cluster_size[c]++;
    }

    // Compressed adjacency with both directions of every edge, then sort and deduplicate.
    std::vector<u64> off(n + 1, 0);
#pragma omp parallel for
    for (size_t i = 0; i < edges.size(); i++) {
        u32 a = map(edges[i].a), b = map(edges[i].b);
        edges[i] = {a, b};
        if (a == b) continue;
        __atomic_fetch_add(&off[a + 1], u64(1), __ATOMIC_RELAXED);
        __atomic_fetch_add(&off[b + 1], u64(1), __ATOMIC_RELAXED);
    }
    for (size_t v = 0; v < n; v++) off[v + 1] += off[v];
    std::vector<u32> adj(off[n]);
    {
        std::vector<u64> pos(off.begin(), off.end() - 1);
#pragma omp parallel for
        for (size_t i = 0; i < edges.size(); i++) {
            u32 a = u32(edges[i].a), b = u32(edges[i].b);
            if (a == b) continue;
            adj[__atomic_fetch_add(&pos[a], u64(1), __ATOMIC_RELAXED)] = b;
            adj[__atomic_fetch_add(&pos[b], u64(1), __ATOMIC_RELAXED)] = a;
        }
    }
    std::vector<IdPair>().swap(edges);

    g.off.assign(n + 1, 0);
#pragma omp parallel for schedule(dynamic, 1024)
    for (size_t v = 0; v < n; v++) {
        auto b = adj.begin() + off[v], e = adj.begin() + off[v + 1];
        std::sort(b, e);
        g.off[v + 1] = std::unique(b, e) - b;
    }
    for (size_t v = 0; v < n; v++) g.off[v + 1] += g.off[v];
    if (g.off[n] == off[n]) {
        g.adj.swap(adj);
        return;
    }
    // Compact in place: destinations never pass their sources.
    for (size_t v = 0; v < n; v++)
        std::copy(adj.begin() + off[v], adj.begin() + off[v] + (g.off[v + 1] - g.off[v]),
                  adj.begin() + g.off[v]);
    adj.resize(g.off[n]);
    g.adj.swap(adj);
}

// ---------- statistics store ----------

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
