"""Small-graph OAC reference. Uses only the Python standard library."""
import argparse
import csv
import math
import re
import statistics
from collections import Counter, defaultdict, deque
from pathlib import Path


def bfs(adj, x, members):
    """Start at x. After the first edge, only cluster members can be visited."""
    distance = {x: 0}
    queue = deque([x])
    while queue:
        v = queue.popleft()
        for u in adj[v]:
            if u in members and u not in distance:
                distance[u] = distance[v] + 1
                queue.append(u)
    return sorted(distance.get(v, math.inf) for v in members)


def brute_distances(edges, clustering):
    """One independent BFS for every adjacent external node and original core."""
    adj = defaultdict(set)
    for u, v in edges:
        if u != v:
            adj[u].add(v)
            adj[v].add(u)

    clusters = defaultdict(set)
    for node, cluster in clustering.items():
        clusters[cluster].add(node)

    result = {}
    for cluster, members in clusters.items():
        if len(members) < 2:
            continue
        candidates = {u for v in members for u in adj[v]} - members
        for x in candidates:
            result[x, cluster] = bfs(adj, x, members)
    return result


def statistic(name):
    if name == "median":
        return statistics.median
    if name == "mean":
        return statistics.mean
    if name == "max":
        return max
    if name.startswith("q"):
        q = float(name[1:])
        if 0 < q <= 1:
            return lambda d: d[max(1, math.ceil(q * len(d) - 1e-9)) - 1]
    raise ValueError("expected median, mean, max or qF with 0 < F <= 1")


def tie_key(seed, node, cluster):
    """Reproduce the toolkit's seeded SplitMix64 ordering only for equal distances."""
    mask = (1 << 64) - 1

    def mix(x):
        x = (x + 0x9e3779b97f4a7c15) & mask
        x = ((x ^ (x >> 30)) * 0xbf58476d1ce4e5b9) & mask
        x = ((x ^ (x >> 27)) * 0x94d049bb133111eb) & mask
        return x ^ (x >> 31)

    return mix(mix(mix(seed) ^ node) ^ cluster)


def assign(clustering, distances, mode, threshold, stat="median", seed=0, candidates="all"):
    """Return the full set of memberships. Newly added nodes never become BFS seeds."""
    summarize = statistic(stat)
    sizes = Counter(clustering.values())
    covered = {v for v, c in clustering.items() if sizes[c] >= 2}
    eligible = defaultdict(dict)
    for (x, c), values in distances.items():
        if x in covered and (mode == "disjoint" or candidates == "unclustered"):
            continue
        if candidates == "clustered" and x not in covered:
            continue
        score = summarize(values)
        if math.isfinite(score) and score <= threshold:
            eligible[x][c] = score

    # Keep every core membership and any singleton that found no new home.
    result = {(v, c) for v, c in clustering.items() if v in covered or v not in eligible}
    for x, scores in eligible.items():
        if mode == "overlap":
            result.update((x, c) for c in scores)
        else:
            best = min(scores.values())
            tied = [c for c in scores if scores[c] == best]
            winner = min(tied, key=lambda c: tie_key(seed, x, c))
            result.add((x, winner))
    return result


def rows(path):
    with path.open() as stream:
        first = True
        for number, line in enumerate(stream, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            try:
                a, b = re.split(r"[,;\s]+", line, maxsplit=2)[:2]
                yield int(a), int(b)
            except ValueError:
                if not (first and (line[0].isalpha() or line[0] == '"')):
                    raise ValueError(f"{path}:{number}: expected two integer columns") from None
            first = False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edgelist", required=True, type=Path)
    parser.add_argument("--clustering", required=True, type=Path)
    parser.add_argument("--mode", required=True, choices=["disjoint", "overlap"])
    parser.add_argument("--B", required=True, type=float)
    parser.add_argument("--stat", default="median")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--candidates", choices=["all", "unclustered", "clustered"])
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--check", type=Path, help="compare with a toolkit membership CSV")
    args = parser.parse_args()
    if args.candidates and args.mode != "overlap":
        parser.error("--candidates requires overlap mode")
    if math.isnan(args.B) or not 0 <= args.seed < 2**64:
        parser.error("invalid threshold or seed")
    for source in (args.edgelist, args.clustering, args.check):
        if source and (args.output.resolve() == source.resolve() or
                       (args.output.exists() and source.exists() and args.output.samefile(source))):
            parser.error("--output must be separate from input and comparison files")
    try:
        clustering = {}
        for v, c in rows(args.clustering):
            if v in clustering and clustering[v] != c:
                parser.error(f"node {v} belongs to multiple clusters")
            clustering[v] = c
        distances = brute_distances(rows(args.edgelist), clustering)
        result = assign(clustering, distances, args.mode, args.B, args.stat,
                        args.seed, args.candidates or "all")
        with args.output.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["node_id", "cluster_id"])
            writer.writerows(sorted(result))
        if args.check:
            got = Counter(rows(args.check))
            expected = Counter(result)
            if got != expected:
                parser.error(f"membership mismatch: {sum((expected - got).values())} missing, "
                             f"{sum((got - expected).values())} extra rows")
            print(f"Matched {len(result)} memberships.")
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
