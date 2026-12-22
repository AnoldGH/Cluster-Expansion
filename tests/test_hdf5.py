"""Read the CLI's example without using any toolkit code. Run with make test-hdf5."""
import json
from pathlib import Path

import h5py

directory = Path(__file__).resolve().parents[1] / "build/api"
metadata = json.loads((directory / "meta.json").read_text())
with h5py.File(directory / "statistics.h5", "r") as f:
    assert f.attrs["schema_version"] == 1
    assert metadata["hash_algorithm"] == "XXH3_64bits"
    for source in ("edgelist", "clustering"):
        assert f.attrs[source + "_xxh3"] == int(metadata[source + "_hash"], 16)
    nodes = f["nodes/node_id"][:]
    clusters = f["nodes/cluster_id"][:]
    assert nodes.tolist() == [-5, 11, 33, 44, 99]
    assert clusters.tolist() == [100, 200, 300]
    assert f["nodes/raw_cluster"][:].tolist() == [0, 0, 1, 1, 2]
    assert f["nodes/cluster_size"][:].tolist() == [2, 2, 1]

    for scope, expected in (("unclustered", [(99, 100), (99, 200)]),
                            ("clustered", [(33, 100), (-5, 200)])):
        data = f[scope]
        offsets = data["cluster_off"][:]
        pairs = []
        for c, cluster in enumerate(clusters):
            for i in range(offsets[c], offsets[c + 1]):
                pairs.append((nodes[data["node"][i]], cluster))
                h = int(data["hist_index"][i])
                start, stop = data["hist_off"][h:h + 2]
                assert data["hist"][start:stop].tolist() == [0, 1, 1]
        assert pairs == expected
