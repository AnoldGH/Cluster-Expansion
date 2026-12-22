// Turns a distance histogram into a single number, the distance from a node to a cluster.
//
// To add a statistic: add a Kind, its name in the constructor, its formula in operator(),
// and mention it in the help text in main.cpp.
#pragma once
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>

#include "common/types.hpp"

constexpr double INF = std::numeric_limits<double>::infinity();

// The statistic chosen with --stat. Usage:
//   Statistic median("median");
//   double dist = median(hist, length);
struct Statistic {
    enum Kind { MEDIAN, MEAN, MAX, QUANTILE } kind;
    double q = 0;  // the fraction, for QUANTILE only

    // Accepts "median", "mean", "max", or "q" followed by a fraction, such as "q0.9".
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

    // Computes the statistic over all members of the cluster.
    //
    // Inputs:
    //   hist    hist[0] is the number of unreachable members, whose distance is infinite;
    //           hist[d] is the number of members at distance d
    //   length  number of entries in hist
    //
    // Example: hist = {0, 1, 2, 1} means distances 1, 2, 2, 3. The median and the mean are
    // both 2, and the maximum is 3.
    //
    // A single unreachable member makes the mean and the maximum infinite. The median and
    // the quantiles are infinite only if they fall on an unreachable member.
    double operator()(const u32* hist, size_t length) const {
        u64 num_members = 0, sum = 0;
        for (size_t d = 0; d < length; d++) {
            num_members += hist[d];
            sum += u64(d) * hist[d];
        }
        // The k-th smallest distance, counting from k = 1.
        auto kth_smallest = [&](u64 k) {
            u64 counted = 0;
            for (size_t d = 1; d < length; d++)
                if ((counted += hist[d]) >= k) return double(d);
            return INF;
        };
        switch (kind) {
            case MEDIAN:
                // The average of the two middle distances. For an odd number of members, both
                // are the same one.
                return (kth_smallest((num_members + 1) / 2) + kth_smallest(num_members / 2 + 1)) /
                       2;
            case MEAN: return hist[0] ? INF : double(sum) / double(num_members);
            case MAX: return kth_smallest(num_members);
            case QUANTILE: {
                // The smallest distance that covers at least a fraction q of the members. The
                // 1e-9 keeps rounding errors from pushing an exact product up by one.
                u64 k = u64(std::ceil(q * double(num_members) - 1e-9));
                return kth_smallest(k ? k : 1);
            }
        }
        return INF;
    }
};
