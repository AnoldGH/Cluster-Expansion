// Parses large text files in parallel by cutting them into chunks at line ends.
#include "input.hpp"

#include <fcntl.h>
#include <omp.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <cctype>
#include <cstring>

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

// Bijective mixing of 64 bits, so that similar inputs give unrelated outputs.
u64 scramble(u64 x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Changing any of these hash functions invalidates existing statistics directories.
u64 hash_block(const char* p, size_t len) {
    u64 h = 0x9e3779b97f4a7c15ULL;
    for (; len >= 8; p += 8, len -= 8) {
        u64 w;
        memcpy(&w, p, 8);
        h = (h ^ w) * 0x9fb21c651e98df25ULL;
        h ^= h >> 32;
    }
    u64 w = 0;
    memcpy(&w, p, len);
    return scramble(h ^ w);
}

// Hash in fixed-size blocks so the result does not depend on the thread count.
u64 fingerprint(const char* p, size_t n) {
    const size_t block = size_t(1) << 24;
    const size_t blocks = (n + block - 1) / block;
    std::vector<u64> part(blocks);
#pragma omp parallel for schedule(dynamic)
    for (size_t b = 0; b < blocks; b++) {
        part[b] = hash_block(p + b * block, std::min(block, n - b * block));
    }
    u64 h = scramble(n + 1);
    for (u64 x : part) h = scramble(h ^ x) + 0x9e3779b97f4a7c15ULL;
    return h;
}

bool is_sep(char c) { return c == ',' || c == '\t' || c == ' ' || c == ';'; }

// Reads an integer of at most 18 digits at p and moves p past it.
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

// Reads the first two integers of the line [p, e).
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
    hash = fingerprint(f.data, f.size);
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
