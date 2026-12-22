# Following a candidate through the code

Start with [augment.hpp](../include/cluster_augment/augment.hpp) for C++ or [main.cpp](../src/cli/main.cpp)
for the CLI. Both call the same distance and selection functions.

| Directory | Responsibility |
|---|---|
| [include/cluster_augment](../include/cluster_augment/) | Public C++ interface |
| [src/cli](../src/cli/) | Command parsing, cache reuse, output and reporting |
| [src/graph](../src/graph/) | ID mapping, membership and compressed sparse row graph |
| [src/distance](../src/distance/) | Scheduling, candidate grouping, histograms and statistics |
| [src/bfs](../src/bfs/) | [Batched BFS walkthrough](bfs.md), search state and traversal |
| [src/assignment](../src/assignment/) | Assignment policies and merging memberships |
| [src/io](../src/io/) | Text input and HDF5 snapshots |
| [src/common](../src/common/) | Shared types, scope, sorting and column counting |

## Data flow

1. **Number the graph.** `graph.cpp` maps original signed IDs to dense indices.
   `NodeTable::raw_cluster` preserves singleton rows for output.
   `core_cluster` excludes them when determining eligibility.
2. **Find adjacent candidates.** `distance.cpp` schedules cores.
   In `cluster_distances.cpp`, `extract_cluster` separates internal edges from
   boundary edges. Each boundary edge links an external candidate to a member
   numbered locally within the core.
3. **Measure distances.** `group_by_attachment` combines candidates with identical
   adjacent members. `bfs.cpp` searches from those members. For node 99 and core
   100 in the [example](method.md), the search starts at 11. The histogram
   `[0, 1, 1]` records zero unreachable members and one each at distances 1 and 2.
4. **Store or retain.** `distance.cpp::collect` packs one candidate scope into
   [PairStats](../src/distance/pair_stats.hpp). The CLI writes each table through `cache.cpp`
   as it arrives. The C++ snapshot retains the requested tables and node labels.
   The graph and per-cluster results are released after computation.
5. **Select and emit.** `selection.cpp` evaluates each distinct histogram once
   per assignment. The median gives 1.5 for node 99. Both policies accept equality
   at the threshold. `for_each_membership` in `selection.hpp` merges original and
   added rows, converting indices back to original IDs.

## Making changes

- For a new histogram statistic, edit `statistic.hpp`, CLI help and tests.
  A metric needing member identities or external paths requires other data.
  The saved histograms contain only counts.
- For a new policy on existing scores, experiment with
  `Distances::for_each_distance`. It visits only stored adjacent pairs.
  For a built-in policy, implement it in `selection.cpp` and expose it through
  `augment.cpp` and `assign_command.cpp`.
- For a new output format, use `Result` or change `assign_command.cpp`.
  The CLI streams the merged rows to avoid allocating a second full clustering.
- For cache changes, start with `dist_command.cpp` for reuse and `cache.cpp`
  for the [HDF5 schema](cache.md). A change in path or eligibility semantics also needs
  cache invalidation, even if the array layout stays the same.

## How stage 1 works

A path from x into C starts with an edge to some member of S = N(x) & C, so
`d(x, c) = 1 + d_C(S, c)`: one breadth-first search inside C started from all of S. Candidates with
the same S share a search, and up to 512 distinct sets are searched together using one bit each.
Only the clusters being processed have working state in memory; no node-to-node matrix is kept.
Clusters run in parallel, and very large ones are split into parallel batches instead.

The BFS budget limits concurrent search state with a minimum of one worker.
Allow additional memory for the graph, candidate groups, and results.
`HistogramView` borrows storage from a single `PairStats` table and expires
when that table is modified or destroyed.
