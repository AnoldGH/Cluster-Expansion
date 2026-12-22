#include "cluster_augment/augment.hpp"

#include <cassert>
#include <set>
#include <stdexcept>

using namespace augment;

void check(const Distances& distances) {
    const auto single = distances.disjoint(1.5);
    assert(single.additions.size() == 1 && single.ties == 1);
    assert(single.additions.front().node == 99);
    assert(single.memberships.size() == 5);
    for (auto row : single.memberships) assert(row.cluster != 300);

    const auto both = distances.overlap(1.5);
    assert(both.memberships.size() == 8 && both.additions.size() == 4);
    assert(distances.overlap(1.5, "mean", Candidates::Clustered).additions.size() == 2);
    assert(distances.disjoint(1.5, "max").additions.empty());
    assert(distances.disjoint(1.0).memberships.size() == 5);
    std::set<std::pair<Id, Id>> pairs;
    distances.for_each_distance("median", [&](Id node, Id cluster, double d) {
        assert(d == 1.5);
        pairs.emplace(node, cluster);
    });
    assert(pairs.size() == 4 && pairs.count({99, 100}) && pairs.count({99, 200}));
    assert(pairs.count({-5, 200}) && pairs.count({33, 100}));
}

int main(int argc, char** argv) {
    assert(argc == 2);
    check(Distances::compute({{-5, 11}, {33, 44}, {-5, 33}, {99, 11}, {99, 44}},
                             {{-5, 100}, {11, 100}, {33, 200}, {44, 200}, {99, 300}}));
    check(Distances::load(argv[1]));
    auto partial = Distances::load(argv[1], Candidates::Unclustered);
    assert(partial.disjoint(2).ties == 1);
    try {
        partial.overlap(2);
        assert(false);
    } catch (const std::runtime_error&) {}
}
