// Basic types and helpers shared by every file.
#pragma once
#include <chrono>
#include <cstdint>
#include <stdexcept>

using u32 = uint32_t;
using u64 = uint64_t;
using i64 = int64_t;

// Stands for "no cluster" or "not set" where a u32 number is expected.
constexpr u32 NONE = UINT32_MAX;

// Thrown for anything the user should be told about; main() prints the message and exits.
struct Error : std::runtime_error {
    using std::runtime_error::runtime_error;
};

// Seconds since an arbitrary moment, for measuring elapsed time.
inline double now_seconds() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}
