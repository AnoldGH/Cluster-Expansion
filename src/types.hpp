// Basic types and helpers shared by every file.
#pragma once
#include <chrono>
#include <cstdint>
#include <stdexcept>

using u32 = uint32_t;
using u64 = uint64_t;
using i64 = int64_t;

constexpr u32 NONE = UINT32_MAX;

struct Error : std::runtime_error {
    using std::runtime_error::runtime_error;
};

inline double now_seconds() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}
