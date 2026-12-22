// Each search starts at the members adjacent to one external candidate.
// See docs/bfs.md for a worked round, including how the masks become counts.
#include "bfs/bfs.hpp"
#include "bfs/traversal.hpp"
#include "common/bit_sliced_counter.hpp"

namespace {

// One bit per distinct attachment set. The initial frontier is at distance 1
// because getting from the external candidate to a seed costs one edge.
template <std::size_t Width>
u64 initialize(bfs::State<Width>& state, const AttachmentSet* sets, u32 count, Hist* hists) {
    u64 remaining = 0;
    for (u32 k = 0; k < count; ++k) {
        for (auto member = sets[k].begin; member != sets[k].end; ++member)
            state.seed(*member, k);
        const auto reached = sets[k].size();
        const auto unseen = u32(state.current.size()) - reached;
        hists[k] = {unseen, reached};
        remaining += unseen;
    }
    return remaining;
}

// Sum one column per search. Once a search has no discoveries it can never
// reach a larger distance, so its histogram needs no trailing zeros.
template <std::size_t Width>
u64 record_discoveries(const bfs::State<Width>& state, u32 count, Hist* hists) {
    BitSlicedCounter<Width> counter;
    for (u32 v : state.next_frontier) counter.add(state.next[v]);
    const auto& counts = counter.counts();
    u64 reached = 0;
    for (u32 k = 0; k < count; ++k) {
        if (!counts[k]) continue;
        hists[k].push_back(counts[k]);
        hists[k][0] -= counts[k];
        reached += counts[k];
    }
    return reached;
}

template <std::size_t Width>
void bfs_batch(const Graph& graph, const AttachmentSet* sets, u32 count, Hist* hists) {
    bfs::State<Width> state(graph.num_nodes());
    // Bin zero tracks unseen members. At termination those members are unreachable.
    u64 remaining = initialize(state, sets, count, hists);

    while (remaining) {
        bfs::discover_next_frontier(graph, state);
        if (state.next_frontier.empty()) break;
        remaining -= record_discoveries(state, count, hists);
        state.advance_frontier();
    }
}

}  // namespace

void batched_bfs(const Graph& graph, const AttachmentSet* sets, u32 count, Hist* hists) {
    if (count <= 64)
        bfs_batch<64>(graph, sets, count, hists);
    else if (count <= 256)
        bfs_batch<256>(graph, sets, count, hists);
    else
        bfs_batch<BATCH_SIZE>(graph, sets, count, hists);
}

// Upper bound for the three per-member mask arrays, excluding frontier lists.
double bfs_state_bytes(u64 n) {
    return 3.0 * sizeof(std::bitset<BATCH_SIZE>) * double(n);
}
