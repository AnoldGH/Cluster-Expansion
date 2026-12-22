// Sorting with a chosen number of threads.
#pragma once
#include <algorithm>
#include <functional>
#include <parallel/algorithm>

// Sorts [first, last) so that comp(a, b) means "a comes before b".
// Uses std::sort if threads is 1 or less. The order of equal elements is unspecified.
template <typename It, typename Comp>
void par_sort(It first, It last, Comp comp, int threads) {
    if (threads > 1)
        __gnu_parallel::sort(first, last, comp,
                             __gnu_parallel::default_parallel_tag(threads));
    else
        std::sort(first, last, comp);
}

// The same, in increasing order.
template <typename It>
void par_sort(It first, It last, int threads) {
    par_sort(first, last, std::less<>(), threads);
}
