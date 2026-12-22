// Reads text files in parallel: the file is cut into chunks at line ends, and each thread
// parses some of them. read_pairs is at the end of the file.
//
// Text is passed around as a pair of pointers: `pos` is the next character to read, and
// `end` is just past the last one.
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

// Makes the contents of a file available as one block of memory, data[0 .. size - 1],
// without reading it all first. The memory is released automatically.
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

// Mixes the bits of a number, so that similar inputs give unrelated outputs.
u64 scramble(u64 x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Hashes `len` bytes starting at p, eight at a time.
//
// Changing this, `scramble` or `fingerprint` makes the program treat all existing statistics
// directories as belonging to other inputs.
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

// Hashes the `size` bytes of a file. The file is split into blocks of a fixed size that are
// hashed in parallel and then combined in order, so the result does not depend on the number
// of threads.
u64 fingerprint(const char* data, size_t size) {
    const size_t block_size = size_t(1) << 24;  // 16 MiB
    const size_t num_blocks = (size + block_size - 1) / block_size;  // rounded up
    std::vector<u64> block_hash(num_blocks);
#pragma omp parallel for schedule(dynamic)
    for (size_t b = 0; b < num_blocks; b++) {
        const size_t first = b * block_size;
        block_hash[b] = hash_block(data + first, std::min(block_size, size - first));
    }
    u64 h = scramble(size + 1);
    for (u64 x : block_hash) h = scramble(h ^ x) + 0x9e3779b97f4a7c15ULL;
    return h;
}

// Whether c separates two columns.
bool is_sep(char c) { return c == ',' || c == '\t' || c == ' ' || c == ';'; }

// Reads one integer at `pos`, stores it in `out`, and moves `pos` past it.
// Returns false if there is no integer, or if it has more than 18 digits (which might not
// fit in 64 bits).
bool parse_int(const char*& pos, const char* end, i64& out) {
    bool negative = false;
    if (pos < end && *pos == '-') {
        negative = true;
        pos++;
    }
    const char* first_digit = pos;
    u64 value = 0;
    while (pos < end && *pos >= '0' && *pos <= '9') value = value * 10 + u64(*pos++ - '0');
    if (pos == first_digit || pos - first_digit > 18) return false;
    out = negative ? -i64(value) : i64(value);
    return true;
}

// Reads the first two integers of one line, given without its newline, into `out`.
// Returns
//    1  if there were two integers
//    0  if the line should be skipped (blank or a comment)
//   -1  if the line is malformed
int parse_line(const char* pos, const char* end, IdPair& out) {
    while (end > pos && (end[-1] == '\r' || end[-1] == ' ')) end--;
    while (pos < end && *pos == ' ') pos++;
    if (pos == end || *pos == '#') return 0;
    if (!parse_int(pos, end, out.a) || pos == end || !is_sep(*pos)) return -1;
    while (pos < end && is_sep(*pos)) pos++;
    if (!parse_int(pos, end, out.b) || (pos < end && !is_sep(*pos))) return -1;
    return 1;
}

// Returns the position of the next newline, or `end` if there is none.
const char* line_end(const char* pos, const char* end) {
    const void* newline = memchr(pos, '\n', end - pos);
    return newline ? static_cast<const char*>(newline) : end;
}

}  // namespace

std::vector<IdPair> read_pairs(const std::string& path, bool is_clustering, u64& hash) {
    MappedFile file(path);
    hash = fingerprint(file.data, file.size);
    const char* begin = file.data;
    const char* end = file.data + file.size;

    // Step 1: if the first line is not numeric, it is the header; continue after it.
    if (begin < end) {
        const char* eol = line_end(begin, end);
        IdPair unused;
        if (parse_line(begin, eol, unused) < 0) {
            std::string header(begin, eol);
            if (!std::isalpha((unsigned char)header[0]) && header[0] != '"')
                throw Error(path + ": cannot parse first line: " + header.substr(0, 100));
            if (is_clustering) {
                size_t cluster_at = header.find("cluster"), node_at = header.find("node");
                if (cluster_at != std::string::npos && node_at != std::string::npos &&
                    cluster_at < node_at)
                    throw Error(path + ": expected node_id before cluster_id");
            }
            begin = eol < end ? eol + 1 : end;
        }
    }

    // Step 2: cut the text into chunks of similar size. Chunk i is cut[i] .. cut[i + 1]. A cut
    // that falls inside a line is moved to the start of the next line.
    const int num_chunks = std::max(1, omp_get_max_threads() * 4);
    std::vector<const char*> cut(num_chunks + 1, end);
    cut[0] = begin;
    for (int i = 1; i < num_chunks; i++) {
        const char* pos = std::max(cut[i - 1], begin + (end - begin) / num_chunks * i);
        if (pos > begin && pos < end && pos[-1] != '\n') {
            pos = line_end(pos, end);
            if (pos < end) pos++;
        }
        cut[i] = pos;
    }

    // Step 3: parse the chunks in parallel. Exceptions cannot leave a parallel loop, so a
    // malformed line is remembered and reported afterwards.
    std::vector<std::vector<IdPair>> chunk_rows(num_chunks);
    std::string bad_line;
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < num_chunks; i++) {
        for (const char* pos = cut[i]; pos < cut[i + 1];) {
            const char* eol = line_end(pos, cut[i + 1]);
            IdPair row;
            int status = parse_line(pos, eol, row);
            if (status > 0) chunk_rows[i].push_back(row);
            if (status < 0) {
#pragma omp critical
                if (bad_line.empty()) bad_line = std::string(pos, std::min<size_t>(eol - pos, 100));
                break;
            }
            pos = eol + 1;
        }
    }
    if (!bad_line.empty())
        throw Error(path + ": expected two integer columns, got: " + bad_line);

    // Step 4: join the rows of all chunks. Those of chunk i start at rows[start[i]].
    std::vector<size_t> start(num_chunks + 1, 0);
    for (int i = 0; i < num_chunks; i++) start[i + 1] = start[i] + chunk_rows[i].size();
    std::vector<IdPair> rows(start[num_chunks]);
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < num_chunks; i++) {
        std::copy(chunk_rows[i].begin(), chunk_rows[i].end(), rows.begin() + start[i]);
        std::vector<IdPair>().swap(chunk_rows[i]);  // releases the memory
    }
    return rows;
}
