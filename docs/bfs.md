# Batched BFS, one round at a time

Start with [bfs_batch](../src/bfs/bfs.cpp). Each iteration discovers members
one edge farther away, counts them for each search, then advances the frontier.
The tricky part is that the same column represents one search in two different
matrices. In the BFS state, each **row is a member**. In the counter, each
**row is a binary digit**.

## 1. Start at distance one

Take the cluster path `0 — 1 — 2 — 3 — 4`. Three external candidates touch it.

| Search | Adjacent members (attachment set) | Distances to members 0 through 4 |
|---|---|---|
| A | {0} | 1, 2, 3, 4, 5 |
| B | {1} | 2, 1, 2, 3, 4 |
| C | {0, 4} | 1, 2, 3, 2, 1 |

An ordinary BFS for C would put 0 and 4 in the queue together. Both start at
distance **1** because C traversed one edge to get there. The first arrival at
each member gives its shortest distance from either seed plus one.

Candidates with identical seeds have identical answers. Before BFS,
[cluster_distances.cpp](../src/distance/cluster_distances.cpp) groups them so
each distinct attachment set takes one search bit. A batch uses the smallest
supported bitset width that fits, either 64, 256 or 512. Unused bits stay zero.

## 2. Read the state

In [State](../src/bfs/bfs_state.hpp), `current[v][k]` tells you whether search
`k` reached member `v` at the current distance. `visited` includes all earlier
rounds too. All masks below show A, B, C from left to right, corresponding to
indices 0, 1, 2. C++ prints a bitset in the reverse order.

```text
                current at d=1          next at d=2
                A   B   C               A   B   C
member 0        1   0   1               0   1   0
member 1        0   1   0               1   0   1
member 2        0   0   0               0   1   0
member 3        0   0   0               0   0   1
member 4        0   0   1               0   0   0
                                        ---------
new members per search                  1   2   2
```

The frontier initially contains 0, 1 and 4. The next frontier contains 0, 1,
2 and 3. A member may occur in both lists because different searches reach
it in different rounds. For example, member 0 was a seed for A and C. B
reaches it in round two.

## 3. Discover the next frontier

[Traversal](../src/bfs/traversal.hpp) has two ways to compute the same masks.

- **Push** starts at active members. Member 0 sends A and C to member 1.
  The expression `current[u] & ~visited[v]` excludes previous arrivals at v.
- **Pull** starts at the destination. Member 1 combines the masks of neighbors
  0 and 2, then retains only missing searches. It gets A and C again.

The code chooses pull when the frontier accounts for over a quarter of all
adjacency entries. Pull checks for early completion every eight neighbors
to reduce the cost of checking a wide mask. Both choices affect timing only.

If two neighbors send the same search to a member, bitwise OR sets that bit
once. Both ends of the path lead C to member 2 in round three, for example.
Member 2 contributes exactly one to C's count for that distance.

## 4. Sum columns using bit planes

[BitSlicedCounter](../src/common/bit_sliced_counter.hpp) receives one mask for
each member in the next frontier. Here is round two in ascending member order.
The actual order does not affect the result.

```text
                            after adding each member
                           0      1      2      3
input row (A B C)         010    101    010    001
bit_planes[0] (ones)      010    111    101    100
bit_planes[1] (twos)      000    000    010    011
```

For B, adding member 2 increments a count of 1. The ones bit changes from 1
to 0 and the twos bit becomes 1. XOR computes the new digit, AND computes the
carry. The carry moves to the next plane in the **same column**. A single
bitset operation handles all columns.

The last column of the table shows the two final masks. Read them vertically
for each search.

```text
                  A   B   C
bit_planes[0]     1   0   0    weight 1
bit_planes[1]     0   1   1    weight 2
planes 2 to 7     0   0   0
                  ---------
counts()          1   2   2
```

An eight-bit column can hold 255. After 255 input rows, the counter adds the
plane values to ordinary 32-bit totals and clears the planes. Calling `counts()`
also flushes any remaining rows. Each BFS round gets a fresh counter.

## 5. Record counts and repeat

Histogram bin 0 starts as the number of unseen members and decreases with
each discovery. When no new members can be reached, the remainder counts
unreachable members. Bins 1 and above count members at each distance.
The final histograms are

```text
distance     0   1   2   3   4   5
A            0   1   1   1   1   1
B            0   1   2   1   1
C            0   2   2   1
```

The three mask arrays occupy `3 × members × sizeof(std::bitset<Width>)`
bytes, plus frontier storage, counters, the graph and results. A dense round
can scan the entire graph. Push can restrict that work to frontier edges.
The implementation retains counts instead of a matrix of individual distances.

## Check the implementation

- [Queue BFS reference](../tests/unit/test_bfs.cpp) checks every histogram.
- [Traversal test](../tests/unit/test_traversal.cpp) compares push and pull each round.
- [Counter test](../tests/unit/test_bit_sliced_counter.cpp) compares every column with an ordinary integer counter.
- `make test-unit` runs the component tests. `make benchmark-bfs` reports the
  median of nine single-batch timings per graph and width, excluding graph construction.
