// Sorting with a chosen number of threads.
#pragma once
#include <algorithm>
#include <functional>
#include <parallel/algorithm>

// Not stable. Uses std::sort when threads <= 1.
template <typename It, typename Comp>
void par_sort(It first, It last, Comp comp, int threads) {
    if (threads > 1)
        __gnu_parallel::sort(first, last, comp,
                             __gnu_parallel::default_parallel_tag(threads));
    else
        std::sort(first, last, comp);
}

template <typename It>
void par_sort(It first, It last, int threads) {
    par_sort(first, last, std::less<>(), threads);
}
