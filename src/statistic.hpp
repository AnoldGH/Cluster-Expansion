// Summarizes a distance histogram as a single number.
#pragma once
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>

#include "types.hpp"

constexpr double INF = std::numeric_limits<double>::infinity();

// The --stat option: median, mean, max or q<fraction>.
struct Statistic {
    enum Kind { MEDIAN, MEAN, MAX, QUANTILE } kind;
    double q = 0;

    explicit Statistic(const std::string& name) {
        if (name == "median")
            kind = MEDIAN;
        else if (name == "mean")
            kind = MEAN;
        else if (name == "max")
            kind = MAX;
        else if (name.size() > 1 && name[0] == 'q') {
            kind = QUANTILE;
            char* end;
            q = strtod(name.c_str() + 1, &end);
            if (*end || !(q > 0 && q <= 1)) throw Error("quantile must be in (0, 1]: " + name);
        } else
            throw Error("unknown statistic '" + name + "' (median, mean, max, or q<fraction>)");
    }

    // Unreachable members make the mean and the maximum infinite; the median and quantiles
    // are infinite only if the member they select is unreachable.
    // h[0] counts unreachable members (distance infinity), h[d] members at distance d.
    double operator()(const u32* h, size_t len) const {
        u64 size = 0, sum = 0;
        for (size_t d = 0; d < len; d++) {
            size += h[d];
            sum += u64(d) * h[d];
        }
        auto kth = [&](u64 k) {  // k-th smallest distance, 1-based
            u64 seen = 0;
            for (size_t d = 1; d < len; d++)
                if ((seen += h[d]) >= k) return double(d);
            return INF;
        };
        switch (kind) {
            case MEDIAN: return (kth((size + 1) / 2) + kth(size / 2 + 1)) / 2;
            case MEAN: return h[0] ? INF : double(sum) / double(size);
            case MAX: return kth(size);
            case QUANTILE: {
                u64 k = u64(std::ceil(q * double(size) - 1e-9));
                return kth(k ? k : 1);
            }
        }
        return INF;
    }
};
