#include "bfs.hpp"

#include <cstring>

namespace {

// Tuning: pull when the frontier has more than 1/PULL_FRACTION of the edges.
constexpr u64 PULL_FRACTION = 4;

// W * 64 bits; bit k belongs to the k-th attachment set of the batch.
template <int W>
struct Bits {
    u64 w[W];
    bool any() const {
        u64 x = 0;
        for (int i = 0; i < W; i++) x |= w[i];
        return x != 0;
    }
};

// Counts, for each bit position, how many added vectors have it set, without looping over
// individual bits on every addition.
//
// Each position has an 8-bit counter stored "sideways": plane[p] holds bit p of all
// counters, so one add() is a binary addition with carries, done for all positions at once.
// Example with 3 positions, adding 101, 100 and 110:
//
//                   after 101   after 100   after 110
//     plane[0]         101         001         111       ones
//     plane[1]         000         100         100       twos
//
// Reading columns: position counts are 1+2 = 3, 1 and 1. The counters hold at most 255, so
// they are moved into `total` after that many additions.
template <int W>
struct ColumnCounter {
    static constexpr int PLANES = 8;
    static constexpr int CAPACITY = (1 << PLANES) - 1;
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
        if (++pending == CAPACITY) flush();
    }
    // Must be called before reading `total`.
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

// At the start of every round:
//   cur[v]   sets that reached v in the previous round, and nothing else
//   seen[v]  sets that have reached v so far, including cur[v]
//   next[v]  zero for all v
// A step fills `next` with the bits that are newly reached (so disjoint from `seen`) and
// lists the affected members in `touched`.
template <int W>
struct BfsState {
    std::vector<Bits<W>> seen, cur, next;
    std::vector<u32> frontier;  // members with a bit in cur
    std::vector<u32> touched;   // members with a bit in next
    Bits<W> full{};             // one bit per attachment set in the batch

    explicit BfsState(u32 n) : seen(n, Bits<W>{}), cur(n, Bits<W>{}), next(n, Bits<W>{}) {}
};

// Pull: each unfinished member gathers from its neighbours, stopping as soon as it has
// everything it lacks. Cheaper than pushing when the frontier is large.
template <int W>
void pull_step(const Subgraph& g, BfsState<W>& s) {
    const u32 n = g.n();
    for (u32 u = 0; u < n; u++) {
        Bits<W> missing;
        for (int i = 0; i < W; i++) missing.w[i] = s.full.w[i] & ~s.seen[u].w[i];
        if (!missing.any()) continue;
        Bits<W> got{};
        for (u64 e = g.off[u]; e < g.off[u + 1]; e++) {
            const Bits<W>& f = s.cur[g.adj[e]];
            u64 lack = 0;
            for (int i = 0; i < W; i++) {
                got.w[i] |= f.w[i];
                lack |= missing.w[i] & ~got.w[i];
            }
            if (!lack) break;
        }
        for (int i = 0; i < W; i++) got.w[i] &= missing.w[i];
        if (!got.any()) continue;
        s.next[u] = got;
        s.touched.push_back(u);
    }
}

// Push: frontier members scatter to their neighbours. Cheaper when the frontier is small.
// Finds the same bits as pull_step.
template <int W>
void push_step(const Subgraph& g, BfsState<W>& s) {
    for (u32 v : s.frontier) {
        const Bits<W> from = s.cur[v];
        for (u64 e = g.off[v]; e < g.off[v + 1]; e++) {
            const u32 u = g.adj[e];
            u64 fresh = 0, had = 0;
            for (int i = 0; i < W; i++) {
                had |= s.next[u].w[i];
                u64 x = from.w[i] & ~s.seen[u].w[i];
                s.next[u].w[i] |= x;
                fresh |= x;
            }
            if (fresh && !had) s.touched.push_back(u);
        }
    }
}

template <int W>
void bfs_batch(const Subgraph& g, const AttachmentSet* sources, u32 count, Hist* out) {
    const u32 n = g.n();
    BfsState<W> s(n);
    u64 remaining = u64(n) * count;  // (member, set) pairs without a distance

    // Distance 1: the attachment sets themselves.
    for (u32 k = 0; k < count; k++) {
        const u64 bit = u64(1) << (k % 64);
        s.full.w[k / 64] |= bit;
        for (const u32* v = sources[k].begin; v != sources[k].end; v++) {
            if (!s.cur[*v].any()) s.frontier.push_back(*v);
            s.cur[*v].w[k / 64] |= bit;
        }
        out[k] = {0, sources[k].size()};
        remaining -= sources[k].size();
    }
    for (u32 v : s.frontier) s.seen[v] = s.cur[v];

    // Each round finds the members one step further away.
    while (remaining && !s.frontier.empty()) {
        u64 frontier_edges = 0;
        for (u32 v : s.frontier) frontier_edges += g.off[v + 1] - g.off[v];
        s.touched.clear();
        if (frontier_edges > g.adj.size() / PULL_FRACTION)
            pull_step(g, s);
        else
            push_step(g, s);

        // Clearing cur here makes it the all-zero `next` of the following round.
        for (u32 v : s.frontier) s.cur[v] = Bits<W>{};
        ColumnCounter<W> counter;
        for (u32 u : s.touched) {
            for (int i = 0; i < W; i++) s.seen[u].w[i] |= s.next[u].w[i];
            counter.add(s.next[u]);
        }
        counter.flush();
        for (u32 k = 0; k < count; k++)
            if (counter.total[k]) {
                out[k].push_back(counter.total[k]);
                remaining -= counter.total[k];
            }
        s.cur.swap(s.next);
        s.frontier.swap(s.touched);
    }

    for (u32 k = 0; k < count; k++) {
        u64 reached = 0;
        for (size_t d = 1; d < out[k].size(); d++) reached += out[k][d];
        out[k][0] = u32(n - reached);
    }
}

}  // namespace

// Smaller batches use narrower vectors.
void batched_bfs(const Subgraph& g, const AttachmentSet* s, u32 count, Hist* out) {
    if (count <= 64)
        bfs_batch<1>(g, s, count, out);
    else if (count <= 256)
        bfs_batch<4>(g, s, count, out);
    else
        bfs_batch<8>(g, s, count, out);
}

// Three vectors (seen, cur, next) of BATCH_SIZE bits per member.
double bfs_state_bytes(u64 n) { return 3.0 * (BATCH_SIZE / 8) * double(n); }
