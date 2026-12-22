#include "common/bit_sliced_counter.hpp"
#include <array>
#include <cassert>
#include <random>

template <size_t N>
void check() {
    std::mt19937 rng(117);
    for (int n : {0, 1, 254, 255, 256, 511, 512, 100000}) {
        BitSlicedCounter<N> counter;
        std::array<u32, N> expected{};
        for (int i = 0; i < n; ++i) {
            std::bitset<N> mask;
            for (size_t k = 0; k < N; ++k) {
                mask[k] = k == 0 || (k != 1 && rng() % 2);
                if (mask[k]) ++expected[k];
            }
            counter.add(mask);
        }
        assert(counter.counts() == expected);
        assert(counter.counts() == expected);
        counter.add(std::bitset<N>().set());
        for (auto& value : expected) ++value;
        assert(counter.counts() == expected);
    }
}

int main() {
    check<64>();
    check<256>();
    check<512>();
}
