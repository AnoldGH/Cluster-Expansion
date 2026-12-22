"""Tests of cluster_augment.

The main test computes all distances and assignments a second time, in the most direct way
possible, and requires the program to give the same answers. brute_distances is therefore the
reference that everything else relies on.

Run `make test`. To test another binary, set the environment variable CLUSTER_AUGMENT.
"""
import csv
import json
import os
import random
import statistics
import subprocess
import sys
import tempfile
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from baseline.oac import assign, brute_distances

BIN = Path(os.environ.get("CLUSTER_AUGMENT") or
           ROOT / "cluster_augment")
INF = float("inf")


def run(*args, ok=True):
    """Runs the program. Fails the test on an error, unless ok=False."""
    p = subprocess.run([str(BIN), *map(str, args)], capture_output=True, text=True)
    if ok and p.returncode:
        raise AssertionError(p.stderr)
    return p


def rows(path):
    """The rows of a CSV file as tuples of strings, without the header."""
    with open(path) as f:
        return [tuple(r) for r in list(csv.reader(f))[1:]]


def random_case(rng, n, k, p_in, p_out, coverage):
    """Makes a random network of n nodes and a clustering with up to k clusters.

    Edges exist with probability p_in inside a cluster and p_out elsewhere. Each node is
    clustered with probability `coverage`. Ids are irregular (gaps, some negative), and there
    are a few duplicate edges and a self-loop. Returns (edges, {node: cluster}).
    """
    ids = rng.sample(range(-50, 10**rng.choice([4, 12])), n)
    label = {v: rng.randrange(k) * 7 - 3 for v in ids if rng.random() < coverage}
    edges = []
    for i, a in enumerate(ids):
        for b in ids[:i]:
            same = a in label and label[a] == label.get(b)
            if rng.random() < (p_in if same else p_out):
                edges.append(rng.choice([(a, b), (b, a)]))
    edges += rng.choices(edges, k=5) + [(ids[0], ids[0])] if edges else []
    rng.shuffle(edges)
    return edges, label


class Case:
    """One network and clustering written to files in tmp, and the program run on them."""

    def __init__(self, tmp, edges, clustering):
        self.dir = Path(tmp)
        self.net, self.clu = self.dir / "net.csv", self.dir / "clu.csv"
        self.net.write_text("source,target\n" + "".join(f"{a},{b}\n" for a, b in edges))
        self.clu.write_text(
            "node_id,cluster_id\n" + "".join(f"{v},{c}\n" for v, c in clustering.items()))

    def dist(self, name="stats", *extra, ok=True):
        """Runs stage 1 with the statistics directory `name`."""
        return run("dist", "--edgelist", self.net, "--clustering", self.clu,
                   "--stats-dir", self.dir / name, *extra, ok=ok)

    def dump(self, name="stats"):
        """The saved distances, in the same form as brute_distances returns them."""
        run("dump", "--stats-dir", self.dir / name, "--output", self.dir / "dump.csv")
        got = {}
        for x, c, unreachable, hist in rows(self.dir / "dump.csv"):
            d = [i for i, h in enumerate(hist.split(), 1) for _ in range(int(h))]
            assert (int(x), int(c)) not in got
            got[int(x), int(c)] = d + [INF] * int(unreachable)
        return got

    def assign(self, mode, B, *extra):
        """Runs stage 2 and returns the new clustering as a set of (node, cluster)."""
        out = self.dir / "out.csv"
        run("assign", "--stats-dir", self.dir / "stats", "--mode", mode, "--B", B,
            "--output", out, *extra)
        r = [(int(v), int(c)) for v, c in rows(out)]
        assert len(r) == len(set(r))
        return set(r)


# The same statistics, computed from a sorted list of distances.
STATS = {"median": statistics.median, "mean": statistics.mean, "max": max,
         "q0.25": lambda d: d[-(-len(d) // 4) - 1]}


class Tests(unittest.TestCase):
    def check_against_definition(self, shard):
        """Every distance and every assignment must match the definitions.

        There are 60 random cases; each of the four shards tests every fourth one, so that they
        can run at the same time.
        """
        shapes = [(40, 4, .3, .05, .7), (80, 3, .08, .03, .6), (60, 25, .5, .05, .6),
                  (150, 3, .04, .02, .5), (30, 1, .1, .1, .5)]
        for i in range(shard, 60, 4):
            rng = random.Random(i)
            edges, label = random_case(rng, *shapes[i % len(shapes)])
            truth = brute_distances(edges, label)
            size = defaultdict(int)
            for c in label.values():
                size[c] += 1
            original = set(label.items())
            core = {v for v, c in label.items() if size[c] > 1}
            with self.subTest(i=i), tempfile.TemporaryDirectory() as tmp:
                case = Case(tmp, edges, label)
                case.dist("stats", "--threads", 1 + i % 4)
                self.assertEqual(case.dump(), truth)
                for name, f in STATS.items():
                    value = {k: float(f(d)) for k, d in truth.items()}
                    best = defaultdict(lambda: INF)
                    for (x, _), d in value.items():
                        best[x] = min(best[x], d)
                    previous = set()
                    for B in (0.99, 1, 1.5, 2, 2.6, 4, 1000):
                        over = {k for k, d in value.items() if d <= B}
                        moved = {x for x, _ in over}
                        keep = {(v, c) for v, c in original if v in core or v not in moved}
                        overlap = case.assign("overlap", B, "--stat", name)
                        self.assertEqual(overlap, keep | over)
                        self.assertEqual(overlap, assign(label, truth, "overlap", B, name))
                        got = case.assign("disjoint", B, "--stat", name, "--seed", i)
                        self.assertEqual(got, assign(label, truth, "disjoint", B, name, i))
                        added = got - original
                        self.assertEqual(len({v for v, _ in got}), len(got))
                        self.assertEqual({x for x, _ in added},
                                         {x for x in best if x not in core and best[x] <= B})
                        self.assertTrue(all(value[k] == best[k[0]] for k in added))
                        self.assertLessEqual(previous, added)
                        previous = added
                        if B < 1:
                            self.assertEqual(got, original)

    def test_baseline_cli(self):
        edges = [(-5, 11), (33, 44), (-5, 33), (99, 11), (99, 44)]
        labels = {-5: 100, 11: 100, 33: 200, 44: 200, 99: 300}
        with tempfile.TemporaryDirectory() as tmp:
            case = Case(tmp, edges, labels)
            case.dist("stats", "--threads", 1)
            output = case.dir / "baseline.csv"
            check = case.dir / "out.csv"
            for mode, extra, count in [("disjoint", ["--seed", "42"], 5),
                                       ("overlap", [], 8),
                                       ("overlap", ["--candidates", "unclustered"], 6),
                                       ("overlap", ["--candidates", "clustered"], 7)]:
                case.assign(mode, 1.5, *extra)
                command = [sys.executable, ROOT / "baseline/oac.py", "--edgelist", case.net,
                           "--clustering", case.clu, "--mode", mode, "--B", "1.5", *extra,
                           "--output", output, "--check", check]
                subprocess.run(command, check=True, capture_output=True)
                self.assertEqual(len(rows(output)), count)
                self.assertCountEqual(rows(output), rows(check))
            with check.open("a") as stream:
                stream.write("99,300\n")  # duplicate singleton row
            failed = subprocess.run(command, capture_output=True, text=True)
            self.assertNotEqual(failed.returncode, 0)
            self.assertIn("1 extra", failed.stderr)

    def test_definition_0(self):
        self.check_against_definition(0)

    def test_definition_1(self):
        self.check_against_definition(1)

    def test_definition_2(self):
        self.check_against_definition(2)

    def test_definition_3(self):
        self.check_against_definition(3)

    def test_large_cluster_many_batches(self):
        # More than 512 distinct attachment sets, sparse enough for long distances.
        rng = random.Random(2)
        core = list(range(600))
        edges = [(v, rng.randrange(max(0, v - 40), v)) for v in core[1:]]
        edges += [(rng.choice(core), rng.choice(core)) for _ in range(60)]
        for x in range(600, 2000):
            edges += [(x, v) for v in rng.sample(core, rng.choice([1, 1, 2, 5]))]
        label = {v: 0 for v in core}
        label.update({v: 1 + v % 9 for v in range(600, 1000)})
        truth = brute_distances(edges, label)
        with tempfile.TemporaryDirectory() as tmp:
            case = Case(tmp, edges, label)
            for name, extra in [("one", ["--threads", 1]), ("many", ["--threads", 8]),
                                ("split", ["--threads", 8, "--mem-gb", "0.0004"]),
                                ("tight", ["--threads", 8, "--mem-gb", "0.0002"])]:
                log = case.dist(name, *extra).stderr
                # The memory limits force the large cluster onto the parallel-batch path,
                # with 3 threads and 1 thread respectively.
                if name in ("split", "tight"):
                    self.assertIn("(1 run with parallel batches)", log)
                    self.assertIn(f"{3 if name == 'split' else 1} of 8 threads fit", log)
                self.assertEqual(case.dump(name), truth)
            # Compare CSV content and order. HDF5 file metadata may vary by run.
            case.dump("one")
            expected = (case.dir / "dump.csv").read_bytes()
            for name in ("many", "split", "tight"):
                case.dump(name)
                self.assertEqual(expected, (case.dir / "dump.csv").read_bytes())

    def test_ties_are_random_and_reproducible(self):
        edges, label = [], {}
        for c in range(2):
            a, b = 2 * c, 2 * c + 1
            edges.append((a, b))
            label[a] = label[b] = c
            edges += [(x, a) for x in range(100, 1100)]
        with tempfile.TemporaryDirectory() as tmp:
            case = Case(tmp, edges, label)
            case.dist()
            one = case.assign("disjoint", 2, "--seed", 5)
            self.assertEqual(one, case.assign("disjoint", 2, "--seed", 5))
            self.assertNotEqual(one, case.assign("disjoint", 2, "--seed", 6))
            self.assertTrue(400 < sum(c for v, c in one if v >= 100) < 600)

    def test_cli_and_ids(self):
        self.assertIn("--scope", run("dist", "--help").stdout)
        self.assertIn("--additions", run("--help-all").stdout)
        lo, hi = -(2**63), 2**63 - 1
        with tempfile.TemporaryDirectory() as tmp:
            case = Case(tmp, [(lo, hi), (hi, 0)], {lo: hi, hi: hi})
            case.net = case.net.rename(case.dir / 'edges"\t.csv')
            case.dist("nested/stats", "--threads", "02")
            stats = case.dir / "nested/stats"
            meta = json.loads((stats / "meta.json").read_text())
            self.assertEqual(meta["edgelist"], str(case.net))
            self.assertRegex(meta["edgelist_hash"], r"^[0-9a-f]{16}$")
            self.assertEqual(case.dump("nested/stats"), {(0, hi): [1, 2]})
            args = ["assign", "--stats-dir", stats, "--output", case.dir / "out",
                    "--mode", "disjoint"]
            run(*args, "--B", "inf", "--seed", "08")
            self.assertEqual(len(rows(case.dir / "out")), 3)
            for extra in [[], ["--B", "nan"], ["--B", 2, "--seed", -1],
                          ["--B", 2, "--candidates", "all"], ["--B", 2, "--unknown"]]:
                self.assertGreater(run(*args, *extra, ok=False).returncode, 0)
            for flag, value in [("--scope", "bad"), ("--threads", 0), ("--mem-gb", 0)]:
                self.assertGreater(case.dist("bad", flag, value, ok=False).returncode, 0)
            for invalid in [lo - 1, hi + 1]:
                case.net.write_text(f"source,target\n{invalid},1\n")
                self.assertIn("integer", case.dist("bad", "--threads", 1, ok=False).stderr)

    def test_empty_and_recovery(self):
        with tempfile.TemporaryDirectory() as tmp:
            case = Case(tmp, [], {})
            case.net.write_bytes(b"")
            case.clu.write_bytes(b"")
            case.dist("stats", "--threads", 1)
            self.assertEqual(case.dump(), {})
            self.assertEqual(case.assign("overlap", 2), set())
            cache = case.dir / "stats/statistics.h5"
            self.assertEqual(json.loads((cache.parent / "meta.json").read_text())["edgelist_hash"],
                             "2d06800538d394c2")  # XXH3-64 of the empty input
            cache.write_bytes(b"truncated")
            self.assertGreater(case.dist("stats", "--threads", 1, ok=False).returncode, 0)
            case.dist("stats", "--force", "--threads", 1)
            self.assertEqual(case.dump(), {})

    def test_reuse_and_errors(self):
        edges, label = random_case(random.Random(3), 60, 3, .3, .05, .6)
        with tempfile.TemporaryDirectory() as tmp:
            case = Case(tmp, edges, label)
            case.dist("stats", "--scope", "unclustered")
            p = run("assign", "--stats-dir", case.dir / "stats", "--mode", "overlap", "--B", 2,
                    "--output", case.dir / "o", ok=False)
            self.assertIn("--scope clustered", p.stderr)
            self.assertIn("reusing", case.dist().stderr)
            stamp = (case.dir / "stats/statistics.h5").stat().st_mtime_ns
            self.assertIn("reusing", case.dist().stderr)
            self.assertEqual(stamp, (case.dir / "stats/statistics.h5").stat().st_mtime_ns)
            self.assertEqual(case.dump(), brute_distances(edges, label))
            # Replacing one scope keeps the other one for unchanged inputs.
            case.dist("stats", "--scope", "clustered", "--force")
            self.assertEqual(case.dump(), brute_distances(edges, label))
            # Different inputs must not silently reuse the old distances.
            case.net.write_text(case.net.read_text() + "1,2\n")
            self.assertIn("different network", case.dist(ok=False).stderr)
            case.dist("stats", "--force")
            self.assertEqual(case.dump(), brute_distances(edges + [(1, 2)], label))
            v = next(iter(label))
            case.clu.write_text(case.clu.read_text() + f"{v},999\n")
            self.assertIn("not disjoint", case.dist("other", ok=False).stderr)


if __name__ == "__main__":
    unittest.main()
