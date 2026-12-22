#include "assignment/selection.hpp"
#include <cassert>

int main() {
    NodeTable nodes;
    nodes.node_id = {99};
    nodes.cluster_id = {100, 200};
    // Both cores have the same distances [1, 2] from candidate 99.
    PairStats pairs{{0, 1, 2}, {0, 0}, {0, 1}, {0, 3, 6}, {0, 1, 1, 0, 1, 1}};
    const Statistic median("median");
    assert(select_disjoint(nodes, pairs, median, 1.4, 0).added.empty());
    auto at_limit = select_disjoint(nodes, pairs, median, 1.5, 0);
    assert(at_limit.added.size() == 1 && at_limit.tied == 1);
    auto higher = select_disjoint(nodes, pairs, median, 2.0, 0);
    assert(higher.added.front().cluster == at_limit.added.front().cluster);
    Selection overlap;
    append_overlap(overlap, pairs, median, 1.5);
    assert(overlap.added.size() == 2);
    assert(overlap.added[0].cluster == 0 && overlap.added[1].cluster == 1);
}
