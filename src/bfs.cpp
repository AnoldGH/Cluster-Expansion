#include "bfs.hpp"

#include <cstring>

namespace {

template <int W>
struct Bits {
    u64 w[W];
    bool any() const {
        u64 x = 0;
        for (int i = 0; i < W; i++) x |= w[i];
        return x != 0;
    }
};

// Counts, for each bit position, how many added vectors have it set. Additions go into
// bit-sliced counters that are flushed every 255 additions, which avoids iterating over
// individual bits.
template <int W>
struct ColumnCounter {
    static constexpr int PLANES = 8;
    Bits<W> plane[PLANES];
    int pending = 0;
    std::vector<u32> total = std::vector<u32>(W * 64, 0);

    ColumnCounter() { memset(plane, 0, sizeof plane); }
    void add(Bits<W> carry) {
        for (int p = 0; p < PLANES && carry.any(); p++)
            for (int i = 0; i < W; i++) {
                u64 t = plane[p].w[i] & carry.w[i];
                plane[p].w[i] ^= carry.w[i];
                carry.w[i] = t;
            }
        if (++pending == 255) flush();
    }
    void flush() {
        if (!pending) return;
        for (int p = 0; p < PLANES; p++)
            for (int i = 0; i < W; i++)
                for (u64 x = plane[p].w[i]; x; x &= x - 1)
                    total[i * 64 + __builtin_ctzll(x)] += 1u << p;
        memset(plane, 0, sizeof plane);
        pending = 0;
    }
};

template <int W>
void bfs_batch(const Subgraph& g, const AttachmentSet* sources, u32 count, Hist* out) {
    const u32 n = g.n();
    std::vector<Bits<W>> seen(n, Bits<W>{}), cur(n, Bits<W>{}), next(n, Bits<W>{});
    std::vector<u32> frontier, touched;
    Bits<W> full{};
    for (u32 k = 0; k < count; k++) full.w[k / 64] |= u64(1) << (k % 64);

    u64 remaining = u64(n) * count;  // (member, candidate) pairs without a distance
    for (u32 k = 0; k < count; k++) {
        out[k].assign(2, 0);
        out[k][1] = u32(sources[k].end - sources[k].begin);
        remaining -= out[k][1];
        for (const u32* s = sources[k].begin; s != sources[k].end; s++) {
            if (!cur[*s].any()) frontier.push_back(*s);
            cur[*s].w[k / 64] |= u64(1) << (k % 64);
        }
    }
    for (u32 v : frontier) seen[v] = cur[v];

    while (remaining && !frontier.empty()) {
        ColumnCounter<W> counter;
        u64 work = 0;
        for (u32 v : frontier) work += g.off[v + 1] - g.off[v];
        touched.clear();
        if (work > g.adj.size() / 4) {
            // Pull: each unfinished member gathers from its neighbours.
            for (u32 u = 0; u < n; u++) {
                Bits<W> missing;
                for (int i = 0; i < W; i++) missing.w[i] = full.w[i] & ~seen[u].w[i];
                if (!missing.any()) continue;
                Bits<W> got{};
                for (u64 e = g.off[u]; e < g.off[u + 1]; e++) {
                    const Bits<W>& f = cur[g.adj[e]];
                    u64 lack = 0;
                    for (int i = 0; i < W; i++) {
                        got.w[i] |= f.w[i];
                        lack |= missing.w[i] & ~got.w[i];
                    }
                    if (!lack) break;
                }
                for (int i = 0; i < W; i++) got.w[i] &= missing.w[i];
                if (!got.any()) continue;
                next[u] = got;
                touched.push_back(u);
            }
        } else {
            // Push: frontier members scatter to their neighbours.
            for (u32 v : frontier)
                for (u64 e = g.off[v]; e < g.off[v + 1]; e++) {
                    const u32 u = g.adj[e];
                    u64 fresh = 0, had = 0;
                    for (int i = 0; i < W; i++) {
                        had |= next[u].w[i];
                        u64 x = cur[v].w[i] & ~seen[u].w[i];
                        next[u].w[i] |= x;
                        fresh |= x;
                    }
                    if (fresh && !had) touched.push_back(u);
                }
        }
        for (u32 v : frontier) cur[v] = Bits<W>{};
        for (u32 u : touched) {
            for (int i = 0; i < W; i++) seen[u].w[i] |= next[u].w[i];
            counter.add(next[u]);
        }
        cur.swap(next);
        frontier.swap(touched);
        counter.flush();
        for (u32 k = 0; k < count; k++)
            if (counter.total[k]) {
                out[k].push_back(counter.total[k]);
                remaining -= counter.total[k];
            }
    }
    for (u32 k = 0; k < count; k++) {
        u64 reached = 0;
        for (size_t d = 1; d < out[k].size(); d++) reached += out[k][d];
        out[k][0] = u32(n - reached);
    }
}

}  // namespace

void batched_bfs(const Subgraph& g, const AttachmentSet* s, u32 count, Hist* out) {
    if (count <= 64)
        bfs_batch<1>(g, s, count, out);
    else if (count <= 256)
        bfs_batch<4>(g, s, count, out);
    else
        bfs_batch<8>(g, s, count, out);
}
