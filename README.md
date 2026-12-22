# cluster_augment

Expands a disjoint clustering by adding nodes to clusters they are close to, using the
distance-based criterion in `OAC_extensions_2026_2027.pdf`.

```
make            # g++ with C++17 and OpenMP; use `make ARCH=x86-64` on CPUs without AVX2
make test       # compares against a direct Python implementation of the definitions

# Stage 1: distances (once per network + clustering)
./cluster_augment dist --edgelist net.edgelist --clustering net.cluster --stats-dir stats/ --threads 16

# Stage 2: assignment (repeat for any B, mode or statistic)
./cluster_augment assign --stats-dir stats/ --mode disjoint --B 2 --output out.cluster
./cluster_augment assign --stats-dir stats/ --mode overlap --stat mean --B 1.8 --output out.cluster
```

Inputs are CSV/TSV with integer ids: `source,target` and `node_id,cluster_id`. A header is
optional. Output is `node_id,cluster_id`; in overlap mode a node may have several rows.
Run with `--help` for all options.

## Definitions

- `dist(x, C)` exists for x outside C with a neighbour in C. Paths use only nodes of C + {x},
  and are unweighted. It is summarized over all members of C (`--stat`, default median).
- **disjoint**: each unclustered node joins its closest cluster if that distance is <= B. Ties are
  broken at random, reproducibly from `--seed`.
- **overlap**: every node, clustered or not, joins every cluster with distance <= B.
  `--candidates` restricts this to clustered or unclustered nodes.
- Distances always refer to the input clusters, not to clusters that have already grown.
- The network is treated as simple and undirected; extra edgelist columns are ignored.
- Members of singleton clusters count as unclustered, and singletons do not attract nodes. A
  singleton's row is dropped from the output if its node joins another cluster.
- The median of an even number of distances is the mean of the middle two.
- Members of C that x cannot reach (C disconnected) are at distance infinity.

## Statistics directory

For each (x, C) pair, `dist` stores how many members of C are at distance 1, 2, 3, ... and how many
are unreachable. Every statistic comes from that histogram, so changing `--stat` or `--B` never
recomputes distances. `dist --scope unclustered` is enough for disjoint mode; a later run with
`--scope all` adds only the missing part. The files record a fingerprint of both inputs, and `dist`
refuses to mix results from different inputs. `dump` writes the histograms as CSV.

## How stage 1 works

A path from x into C starts with an edge to some member of S = N(x) & C, so
`d(x, c) = 1 + d_C(S, c)`: one breadth-first search inside C started from all of S. Candidates with
the same S share a search, and up to 512 distinct sets are searched together using one bit each.
Only the clusters being processed have working state in memory; no node-to-node matrix is kept.
Clusters run in parallel, and very large ones are split into parallel batches instead.

## Code layout

| File in `src/` | Contents |
|---|---|
| `main.cpp` | command line |
| `dist.cpp` | stage 1: what to compute, in which order, and saving it |
| `cluster_distances.cpp` | stage 1 for one cluster: candidates, attachment sets, batches |
| `bfs.cpp` | the batched search inside a cluster (speed-critical) |
| `assign.cpp` | stage 2: choosing and writing memberships, `dump` |
| `statistic.hpp` | median, mean, max and quantiles of a histogram |
| `store.cpp` | reading and writing the statistics directory |
| `input.cpp`, `graph.cpp` | parsing text files; building the network and clustering |
| `types.hpp`, `scope.hpp`, `parallel_sort.hpp` | small shared definitions |
