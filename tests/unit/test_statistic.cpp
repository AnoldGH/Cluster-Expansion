#include "distance/statistic.hpp"
#include <cassert>

int main() {
    const u32 bins[] = {0, 1, 1, 0, 2};  // 1, 2, 4, 4
    assert(Statistic("median")(bins, 5) == 3);
    assert(Statistic("q0.5")(bins, 5) == 2);
    assert(Statistic("mean")(bins, 5) == 2.75);
    assert(Statistic("max")(bins, 5) == 4);
    const u32 disconnected[] = {1, 2};  // 1, 1, infinity
    assert(Statistic("median")(disconnected, 2) == 1);
    assert(Statistic("mean")(disconnected, 2) == INF);
    assert(Statistic("max")(disconnected, 2) == INF);
}
