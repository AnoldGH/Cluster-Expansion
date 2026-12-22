# Reading statistics.h5

Each statistics directory contains a self-contained HDF5 snapshot and a human-readable
`meta.json` with input paths, counts, and fingerprints. Copying the HDF5 file alone
is sufficient for assignment. The root attributes are unsigned 64-bit integers.

| Attribute | Meaning |
|---|---|
| `schema_version` | 1 |
| `edgelist_xxh3` | XXH3-64 of the entire edge file, seed zero |
| `clustering_xxh3` | XXH3-64 of the entire membership file, seed zero |

The JSON sidecar renders each hash as 16 hexadecimal digits. Changes in whitespace
or row order change the input bytes and can trigger recomputation.

## Reading the worked example

Run `make test-api` to create the [worked example](method.md) under `build/api`.
This code prints the original candidate ID, original cluster ID and distance bins.

```python
import h5py

with h5py.File("build/api/statistics.h5", "r") as f:
    nodes = f["nodes/node_id"]
    clusters = f["nodes/cluster_id"]
    pairs = f["unclustered"]
    offsets = pairs["cluster_off"][:]
    for c, cluster in enumerate(clusters):
        for i in range(offsets[c], offsets[c + 1]):
            node = nodes[pairs["node"][i]]
            h = int(pairs["hist_index"][i])
            start, stop = pairs["hist_off"][h:h + 2]
            print(node, cluster, pairs["hist"][start:stop])
```

The output is `99 100 [0 1 1]` and `99 200 [0 1 1]`. Each cluster has zero
unreachable members, one at distance 1 and one at distance 2.

## Dataset reference

All datasets are one-dimensional. Indices start at zero and slices exclude the
end offset. The `nodes` group describes the original clustering.

| Dataset | Type | Meaning |
|---|---|---|
| `node_id` | int64 | Original ID at each internal node index |
| `cluster_id` | int64 | Original ID at each internal cluster index |
| `raw_cluster` | uint32 | Cluster index for each node, or 4294967295 if absent |
| `cluster_size` | uint32 | Original member count for each cluster |

The `unclustered` and `clustered` groups each use the layout below. An absent
group means that scope was never computed. An empty group of candidates still
has all five datasets. Singletons are candidates in `unclustered`.

| Dataset | Type | Meaning |
|---|---|---|
| `cluster_off` | uint64 | Pair offsets for each cluster, followed by total pair count |
| `node` | uint32 | Candidate node index per pair |
| `hist_index` | uint32 | Histogram index per pair. Several pairs can share one |
| `hist_off` | uint64 | Histogram offsets, followed by the total number of bins |
| `hist` | uint32 | Concatenated counts. Bin 0 of each histogram counts unreachable members |

## Updating a snapshot

Run one writer per directory. When extending a cache, the writer copies reusable
groups into a temporary HDF5 file, adds the newly computed groups, then renames
the file. Allow space for both snapshots during an update. For changed inputs,
`--force` drops all previous scopes. With unchanged inputs it replaces only the
requested scopes. Use `--force --scope all` to rebuild a damaged snapshot.
