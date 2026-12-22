#pragma once
#include <array>
#include <bitset>
#include "common/types.hpp"

// Sum the columns of a Boolean matrix supplied one row at a time.
// Each column is a counter, with its low bit in bit_planes[0].
//
//                  column  0  1  2  3
//     bit_planes[0]        1  1  0  1   weight 1
//     bit_planes[1]        0  1  1  0   weight 2
//     bit_planes[2]        1  0  1  0   weight 4
//     (higher bits zero)   -----------
//     column sum           5  3  6  1
template <std::size_t Width>
class BitSlicedCounter {
    using Mask = std::bitset<Width>;
    static constexpr unsigned counter_bits = 8;
    static constexpr unsigned capacity = (1u << counter_bits) - 1;

    std::array<Mask, counter_bits> bit_planes{};
    std::array<u32, Width> totals{};
    unsigned pending = 0;

    void flush() {
        if (!pending) return;
        for (unsigned p = 0; p < counter_bits; ++p) {
            auto& plane = bit_planes[p];
            if (plane.none()) continue;
            for (std::size_t k = 0; k < Width; ++k)
                totals[k] += u32(plane[k]) << p;
            plane.reset();
        }
        pending = 0;
    }

public:
    void add(Mask carry) {
        // All columns perform binary addition together. Carries move to
        // the next plane, staying in the same column.
        for (auto& plane : bit_planes) {
            if (carry.none()) break;
            const auto next_carry = plane & carry;
            plane ^= carry;
            carry = next_carry;
        }
        if (++pending == capacity) flush();
    }

    const std::array<u32, Width>& counts() {
        flush();
        return totals;
    }
};
