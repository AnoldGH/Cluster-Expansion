// How the batched search works
//
// An ordinary BFS from one candidate keeps one bit per member: "has it been reached?".
// Here every member has one bit PER CANDIDATE, so a single pass over the cluster's edges
// advances all candidates of the batch. Bit k always belongs to sets[k].
//
// The search runs in rounds. Round 1 is given: the attachment sets are at distance 1.
// Each later round finds the members that are one step further away, and counts them.
#include "bfs/bfs.hpp"

#include <cstring>

namespace {

// A round uses pull_step if the frontier's members have more than 1/PULL_FRACTION of the
// cluster's edges, and push_step otherwise. This affects speed only, not results.
constexpr u64 PULL_FRACTION = 4;

// One bit for each candidate of the batch, stored in W 64-bit words.
// Bit k is bit (k % 64) of w[k / 64].
template <int W>
struct Bits {
    u64 w[W];

    // True if at least one bit is set.
    bool any() const {
        u64 combined = 0;
        for (int i = 0; i < W; i++) combined |= w[i];
        return combined != 0;
    }
};

// Counts, for each candidate k, how many of the added Bits have bit k set. The search uses
// it to count how many members each candidate reached in a round.
//
// Checking all 512 bits of every added value would be slow. Instead, each candidate has an
// 8-bit counter stored "sideways": plane[p] holds bit p of all the counters. Adding a value
// is then one binary addition with carries, done for all candidates at once.
//
// Example with 3 candidates, adding 101, then 100, then 110:
//
//                   after 101   after 100   after 110
//     plane[0]         101         001         111       ones
//     plane[1]         000         100         100       twos
//
// Reading down the columns gives the counts: 1+2 = 3 for the first candidate, 1 and 1 for
// the others. An 8-bit counter holds at most 255, so the counters are emptied into `total`
// after 255 additions.
//
// Usage: call add() any number of times, then flush(), then read total[k].
template <int W>
struct ColumnCounter {
    static constexpr int PLANES = 8;
    static constexpr int CAPACITY = (1 << PLANES) - 1;
    Bits<W> plane[PLANES];
    int pending = 0;  // additions since the last flush
    std::vector<u32> total = std::vector<u32>(W * 64, 0);

    ColumnCounter() { memset(plane, 0, sizeof plane); }

    // Adds 1 to the counter of every candidate whose bit is set in `value`.
    void add(Bits<W> value) {
        // `value` becomes the carry into the next plane; stop when nothing is carried.
        for (int p = 0; p < PLANES && value.any(); p++)
            for (int i = 0; i < W; i++) {
                u64 carry = plane[p].w[i] & value.w[i];
                plane[p].w[i] ^= value.w[i];
                value.w[i] = carry;
            }
        if (++pending == CAPACITY) flush();
    }

    // Moves the 8-bit counters into `total` and resets them.
    void flush() {
        if (!pending) return;
        for (int p = 0; p < PLANES; p++)
            for (int i = 0; i < W; i++)
                // Visit each set bit; `rest &= rest - 1` clears the lowest one.
                for (u64 rest = plane[p].w[i]; rest; rest &= rest - 1)
                    total[i * 64 + __builtin_ctzll(rest)] += 1u << p;
        memset(plane, 0, sizeof plane);
        pending = 0;
    }
};

// The progress of one batch. The first three vectors have one entry per member v.
//
// At the start of every round:
//   seen[v]     candidates that have reached v so far
//   current[v]  candidates that reached v in the previous round (also included in seen)
//   next[v]     zero
// pull_step or push_step then fills next[v] with the candidates that reach v for the first
// time in this round.
template <int W>
struct BfsState {
    std::vector<Bits<W>> seen, current, next;
    std::vector<u32> frontier;  // the members v where current[v] is not zero
    std::vector<u32> touched;   // the members v where next[v] is not zero
    Bits<W> all{};              // the bits of all candidates in the batch

    explicit BfsState(u32 n) : seen(n, Bits<W>{}), current(n, Bits<W>{}), next(n, Bits<W>{}) {}
};

// Advances the search by one round, looking from the unreached members backwards.
//
// Every member that some candidate has not reached yet asks its neighbours which
// candidates reached them in the previous round. It stops asking once nothing is missing,
// which makes this the faster choice when much of the cluster was just reached.
//
// Reads state.seen and state.current; fills state.next and state.touched.
template <int W>
void pull_step(const Graph& cluster, BfsState<W>& state) {
    const u32 n = cluster.num_nodes();
    for (u32 v = 0; v < n; v++) {
        Bits<W> missing;  // candidates that have not reached v
        for (int i = 0; i < W; i++) missing.w[i] = state.all.w[i] & ~state.seen[v].w[i];
        if (!missing.any()) continue;

        Bits<W> reached_now{};  // candidates that reached a neighbour of v last round
        for (u64 e = cluster.off[v]; e < cluster.off[v + 1]; e++) {
            const Bits<W>& from_neighbour = state.current[cluster.adj[e]];
            u64 still_missing = 0;
            for (int i = 0; i < W; i++) {
                reached_now.w[i] |= from_neighbour.w[i];
                still_missing |= missing.w[i] & ~reached_now.w[i];
            }
            if (!still_missing) break;
        }

        // Drop the candidates that had already reached v in an earlier round.
        for (int i = 0; i < W; i++) reached_now.w[i] &= missing.w[i];
        if (!reached_now.any()) continue;
        state.next[v] = reached_now;
        state.touched.push_back(v);
    }
}

// Advances the search by one round, looking from the frontier forwards.
//
// Every member reached in the previous round passes its candidates on to its neighbours.
// Only the frontier's edges are visited, so this is the faster choice for small frontiers.
//
// Produces the same state.next as pull_step, and the same state.touched in another order.
template <int W>
void push_step(const Graph& cluster, BfsState<W>& state) {
    for (u32 u : state.frontier) {
        const Bits<W> from = state.current[u];
        for (u64 e = cluster.off[u]; e < cluster.off[u + 1]; e++) {
            const u32 v = cluster.adj[e];
            u64 any_new = 0;         // nonzero if u brings v a candidate it has not seen
            u64 already_listed = 0;  // nonzero if v is already in state.touched
            for (int i = 0; i < W; i++) {
                already_listed |= state.next[v].w[i];
                u64 new_bits = from.w[i] & ~state.seen[v].w[i];
                state.next[v].w[i] |= new_bits;
                any_new |= new_bits;
            }
            if (any_new && !already_listed) state.touched.push_back(v);
        }
    }
}

// Does the work of batched_bfs (see bfs.hpp for the inputs and the output) for up to
// 64 * W attachment sets.
template <int W>
void bfs_batch(const Graph& cluster, const AttachmentSet* sets, u32 num_sets, Hist* hists) {
    const u32 n = cluster.num_nodes();
    BfsState<W> state(n);
    // Number of (member, candidate) pairs whose distance is still unknown.
    u64 remaining = u64(n) * num_sets;

    // Step 1: the members of each attachment set are at distance 1.
    for (u32 k = 0; k < num_sets; k++) {
        const u64 bit = u64(1) << (k % 64);
        state.all.w[k / 64] |= bit;
        for (const u32* v = sets[k].begin; v != sets[k].end; v++) {
            if (!state.current[*v].any()) state.frontier.push_back(*v);
            state.current[*v].w[k / 64] |= bit;
        }
        hists[k] = {0, sets[k].size()};
        remaining -= sets[k].size();
    }
    for (u32 v : state.frontier) state.seen[v] = state.current[v];

    // Step 2: each round finds the members one step further away, until every distance is
    // known or nothing new can be reached.
    while (remaining && !state.frontier.empty()) {
        // 2a. Find who reaches which member for the first time.
        u64 frontier_edges = 0;
        for (u32 v : state.frontier) frontier_edges += cluster.off[v + 1] - cluster.off[v];
        state.touched.clear();
        if (frontier_edges > cluster.adj.size() / PULL_FRACTION)
            pull_step(cluster, state);
        else
            push_step(cluster, state);

        // 2b. Clear `current`, which becomes the all-zero `next` of the following round.
        for (u32 v : state.frontier) state.current[v] = Bits<W>{};

        // 2c. Mark the new members as seen, and count them for each candidate.
        ColumnCounter<W> counter;
        for (u32 v : state.touched) {
            for (int i = 0; i < W; i++) state.seen[v].w[i] |= state.next[v].w[i];
            counter.add(state.next[v]);
        }
        counter.flush();

        // 2d. Append the counts to the histograms. A candidate that reached nothing is
        // finished, since distances have no gaps, so nothing is appended for it again.
        for (u32 k = 0; k < num_sets; k++)
            if (counter.total[k]) {
                hists[k].push_back(counter.total[k]);
                remaining -= counter.total[k];
            }

        // 2e. The newly reached members are the frontier of the next round.
        state.current.swap(state.next);
        state.frontier.swap(state.touched);
    }

    // Step 3: members that were never reached go into hists[k][0].
    for (u32 k = 0; k < num_sets; k++) {
        u64 reached = 0;
        for (size_t d = 1; d < hists[k].size(); d++) reached += hists[k][d];
        hists[k][0] = u32(n - reached);
    }
}

}  // namespace

// Picks the number of 64-bit words per member: small batches do not need all 512 bits.
void batched_bfs(const Graph& cluster, const AttachmentSet* sets, u32 num_sets, Hist* hists) {
    if (num_sets <= 64)
        bfs_batch<1>(cluster, sets, num_sets, hists);
    else if (num_sets <= 256)
        bfs_batch<4>(cluster, sets, num_sets, hists);
    else
        bfs_batch<8>(cluster, sets, num_sets, hists);
}

// BfsState has three vectors (seen, current, next) with BATCH_SIZE bits per member.
double bfs_state_bytes(u64 n) { return 3.0 * (BATCH_SIZE / 8) * double(n); }
