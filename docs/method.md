# Augmentation rules

The OAC proposal describes two policies for growing disjoint cores. The implementation
uses the following conventions, including how to handle singletons and which paths to count.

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

A pair with infinite summary distance never qualifies, even with `--B inf`.
An unreachable member makes the mean and maximum infinite. Quantile `qF` takes
the value at rank ceil(F × cluster size), counting from one, with 0 < F ≤ 1.
Thus `q0.5` can differ from `median` on even-sized clusters.

## Worked example

Start with core 100 containing −5 and 11, core 200 containing 33 and 44,
and singleton 300 containing 99. Here are all five edges.

```
  -5 ───── 33
   │        │
  11       44
    ╲     ╱
       99
```

For node 99, the distances to 11 and −5 are 1 and 2. Its median distance to
core 100 is 1.5. The same calculation gives 1.5 for core 200.
The cross-edge also makes −5 eligible for 200 and 33 eligible for 100.

| Mode at B = 1.5 | Added memberships | Final rows |
|---|---|---|
| Disjoint | 99 joins one core, chosen by the seed | 5 |
| Overlap, unclustered only | 99 joins both cores | 6 |
| Overlap, all | 99 joins both, −5 joins 200, 33 joins 100 | 8 |

In each case the singleton row disappears. With the maximum statistic at the
same threshold, all four scores are 2 and the original five rows remain.
The [API test](../tests/integration/test_api.cpp) uses this graph.
