# cluster_augment

Expands a disjoint clustering by adding nodes to clusters they are close to, using the
distance-based criterion in `OAC_extensions_2026_2027.pdf`.

Building requires C++17, OpenMP and the HDF5 development libraries including
the C++ bindings (for example, `libhdf5-dev` on Debian). The Makefile checks
pkg-config and Conda. Use `make HDF5_PREFIX=/path/to/hdf5` for a custom installation.
Run `make clean` before switching HDF5 installations.

```
make            # g++ with C++17 and OpenMP; use `make ARCH=x86-64` on CPUs without AVX2
make test       # compares against a direct Python implementation of the definitions

# Stage 1: distances (once per network + clustering)
./cluster_augment dist --edgelist net.edgelist --clustering net.cluster --stats-dir stats/ --threads 16

# Stage 2: assignment (repeat for any B, mode or statistic)
./cluster_augment assign --stats-dir stats/ --mode disjoint --B 2 --output disjoint.csv
./cluster_augment assign --stats-dir stats/ --mode overlap --stat mean --B 1.8 --output overlap.csv
```

Inputs are CSV/TSV with integer ids: `source,target` and `node_id,cluster_id`. A header is
optional. Output is `node_id,cluster_id`; in overlap mode a node may have several rows.
Use `--help-all` for every option or `assign --help` for one command.
IDs may span the full signed 64-bit range. Missing parent directories for
`--stats-dir` are created automatically by `dist`.

The [third-party headers](third_party/README.md) are included for offline builds.
CLI11, nlohmann/json, mio and xxHash need no separate installation.

## Check the optimized result with ordinary BFS

[baseline/oac.py](baseline/oac.py) runs on Python 3 using only the standard
library. It reads the original inputs and runs a separate queue BFS from each
external node into each adjacent core. It stores individual member distances,
including infinity for unreachable members. Use it on small graphs or samples.

After the disjoint example above, run

```bash
python3 baseline/oac.py --edgelist net.edgelist --clustering net.cluster \
    --mode disjoint --B 2 --output reference.csv --check disjoint.csv
```

Omit `--check` to run independently. The comparison ignores row order, counts
duplicate rows, and exits with an error on disagreement. Use the same `--stat`,
`--seed`, and overlap `--candidates` as the toolkit. The defaults are median,
seed 0, and all candidates for overlap. Both implementations use the same
seeded tie rule so even tied placements are comparable.

`make test` compares full distance distributions and memberships on 60 random
graphs. This checks implementation agreement with the [OAC rules](docs/method.md).
Evaluating clustering quality requires a separate experiment.

## Choose candidates

`dist --scope` controls which distances you save. `assign --candidates` filters
the saved distances used in overlap mode. Both default to `all`.

| Goal | Minimum dist scope | Assignment options |
|---|---|---|
| Put uncovered nodes in their closest qualifying core | unclustered | `--mode disjoint` |
| Put uncovered nodes in every qualifying core | unclustered | `--mode overlap --candidates unclustered` |
| Give existing core members additional memberships | clustered | `--mode overlap --candidates clustered` |
| Allow both kinds of additions | all | `--mode overlap` |

Singletons count as uncovered. Distances use the original cores and paths inside
the candidate plus the core. See [rules and worked example](docs/method.md).

## Statistics directory

The cache is now `statistics.h5`. Recompute legacy `.bin` caches with `dist`.
See the [HDF5 schema and Python example](docs/cache.md). To verify interoperability,
run `make test-hdf5 PYTHON=/path/to/python` with an interpreter that has h5py.

For each (x, C) pair, `dist` stores how many members of C are at distance 1, 2, 3, ... and how many
are unreachable. Every statistic comes from that histogram, so changing `--stat` or `--B` never
recomputes distances. `dist --scope unclustered` is enough for disjoint mode; a later run with
`--scope all` adds only the missing part. The files record a fingerprint of both inputs, and `dist`
refuses to mix results from different inputs. `dump` writes the histograms as CSV.

## C++ experiments

Build with `make build/libaugment.a`. Save this as `example.cpp` and compile with
`g++ -std=c++17 -fopenmp -Iinclude example.cpp build/libaugment.a $(make -s hdf5-libs) -o example`.

```cpp
#include "cluster_augment/augment.hpp"
#include <iostream>

int main() {
    auto distances = augment::Distances::compute(
        {{-5, 11}, {33, 44}, {-5, 33}, {99, 11}, {99, 44}},  // edges
        {{-5, 100}, {11, 100}, {33, 200}, {44, 200}, {99, 300}});  // memberships

    auto one = distances.disjoint(1.5);
    auto all = distances.overlap(1.5);
    std::cout << one.additions.size() << " " << all.additions.size() << "\n";  // 1 4
}
```

Use `augment::Distances::load("stats/")` to reuse CLI results. For a partial
cache pass the matching second argument, e.g. `augment::Candidates::Unclustered`.
Each result owns its full `memberships` and its `additions` in original IDs.
Use `OMP_NUM_THREADS` to set parallelism. See the [public header](include/cluster_augment/augment.hpp), [developer guide](docs/architecture.md) and [BFS walkthrough](docs/bfs.md).
