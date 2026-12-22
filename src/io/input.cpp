// Reads text files in parallel: the file is cut into chunks at line ends, and each thread
// parses some of them. read_pairs is at the end of the file.
//
// Text is passed around as a pair of pointers: `pos` is the next character to read, and
// `end` is just past the last one.
#include "io/input.hpp"

#define XXH_INLINE_ALL
#include <xxhash.h>
#include <mio.hpp>
#include <omp.h>
#include <filesystem>

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cstring>

namespace {

// Whether c separates two columns.
bool is_sep(char c) { return c == ',' || c == '\t' || c == ' ' || c == ';'; }

// Reads one integer at `pos`, stores it in `out`, and moves `pos` past it.
bool parse_int(const char*& pos, const char* end, i64& out) {
    const auto parsed = std::from_chars(pos, end, out);
    if (parsed.ec != std::errc{}) return false;
    pos = parsed.ptr;
    return true;
}

// Reads the first two integers of one line, given without its newline, into `out`.
// Returns
//    1  if there were two integers
//    0  if the line should be skipped (blank or a comment)
//   -1  if the line is malformed
int parse_line(const char* pos, const char* end, augment::Row& out) {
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

std::vector<augment::Row> read_pairs(const std::string& path, bool is_clustering, u64& hash) {
    if (!std::filesystem::is_regular_file(path)) throw Error("not a regular file: " + path);
    // mmap requires a nonzero length. Empty edge lists and clusterings are valid.
    if (std::filesystem::file_size(path) == 0) {
        hash = XXH3_64bits("", 0);
        return {};
    }
    std::error_code error;
    auto file = mio::make_mmap_source(path, error);
    if (error) throw Error("cannot map " + path + ": " + error.message());
    hash = XXH3_64bits(file.data(), file.size());
    const char* begin = file.data();
    const char* end = begin + file.size();

    // Step 1: if the first line is not numeric, it is the header; continue after it.
    if (begin < end) {
        const char* eol = line_end(begin, end);
        augment::Row unused;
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
    std::vector<std::vector<augment::Row>> chunk_rows(num_chunks);
    std::string bad_line;
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < num_chunks; i++) {
        for (const char* pos = cut[i]; pos < cut[i + 1];) {
            const char* eol = line_end(pos, cut[i + 1]);
            augment::Row row;
            int status = parse_line(pos, eol, row);
            if (status > 0) chunk_rows[i].push_back(row);
            if (status < 0) {
#pragma omp critical
                if (bad_line.empty()) bad_line = std::string(pos, std::min<size_t>(eol - pos, 100));
                break;
            }
            pos = eol < cut[i + 1] ? eol + 1 : eol;
        }
    }
    if (!bad_line.empty())
        throw Error(path + ": expected two integer columns, got: " + bad_line);

    // Step 4: join the rows of all chunks. Those of chunk i start at rows[start[i]].
    std::vector<size_t> start(num_chunks + 1, 0);
    for (int i = 0; i < num_chunks; i++) start[i + 1] = start[i] + chunk_rows[i].size();
    std::vector<augment::Row> rows(start[num_chunks]);
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < num_chunks; i++) {
        std::copy(chunk_rows[i].begin(), chunk_rows[i].end(), rows.begin() + start[i]);
        std::vector<augment::Row>().swap(chunk_rows[i]);  // releases the memory
    }
    return rows;
}
