# Cyclic window graph search 1.1

The general model and proofs are in [cyclic-window-algebra.md](cyclic-window-algebra.md).
The source tree contains seven C17 tools. The specialized minimum-cover
enumeration lives in `srg16`. General target analysis lives in `realize`,
and `construct` generates whole words directly from the algebra.

## New experiments

```sh
make -j
./srg16 -i 0 -r | ./realize -I
./srg16 -i 0 -l | wc -l
./construct -n 10 | ./realize -n 10
./construct -n 12 -s 0x7ff
./construct -n 8 -i 200 -x 55
python3 xor.py --rows | ./realize -W | ./realize -n 8
./cuts --full
```

* `srg16 -r` emits the 16 rows of the given labeled graph. `-l` lists
  every legal word in ascending order, including for infeasible targets.
  Use `-x` or `-i INDEX` with either. Index zero has 111 legal words yet
  their entire union covers only 65 of the required 80 edges.
* `realize -I` emits the adjacency rows of the unique largest realizable
  subgraph of a symmetric loopless target. `-A` gives the supported
  directed arrows. `-L` only removes unsupported predecessors and
  successors until stable. The latter two accept asymmetric domains
  and loops. All three take and emit one hex row per vertex. A zero
  interior represents the empty union. The cover modes require at
  least one word, so they reject the all-zero graph.
* `realize -W` is a serial, low-memory alternative to `-t` for obtaining
  a cover. It tries both directions for each chosen uncovered edge
  and traces the path with the most arrows to still-uncovered pairs.
  The score can count both arrows in a two-cycle. Feasibility is exact.
  The resulting cover size is a heuristic upper bound. On the supplied
  primitive SRG(256,225,196,210), `-W` gives 187 layers and `-t` gives
  2,372. The file `rook256.words` is the smaller witness. Run
  `./realize -n 8 < rook256.words` to check the parameters.
* `construct` emits all legal words for the Pascal cut, in Gray order
  of the free coefficients. Use `-s` for one coefficient mask. Bit r
  toggles the sequence binom(i,r) modulo two. Use `-i I -x X` at
  order 4 or above for one word sending I to X and changing the
  highest or lowest label bit everywhere else. I equal to X deliberately
  requests a loop. The generator supports orders 2 through 30. Output
  in all-word mode is quadratic in the vertex count, so use `-s` at
  large orders. The two direct constructions are serial.
* `cuts` computes a census through 16 vertices, or 32 with `--full`.
  It also tests all normalized endpoint-bipermutive tables through 64
  vertices and one table at 128. It uses a vertex-cover reduction to
  count minimum undirected covers.
* `make check-algebra` verifies new features. `make check-full` includes
  these checks, the earlier tests, all single edge deletions at orders 3 through 7,
  and the 32-vertex cut census.
  `python3 construct.py` independently tests the direct switch
  construction on all ordered pairs at orders 4 through 8.
  Python scripts require Python 3.10+ and the standard library.

## Build and run

Use GNU Make and GCC on Linux. The only runtime requirements are libc and
POSIX threads. The default build targets the local CPU. For a portable binary
on the same architecture use `make clean && make -j CFLAGS=-O3`.
Python 3.10+ and its standard library are used for tests and example generation.

```sh
make -j
make check
make verify-results
./srg16 -j 0 -a -e 2000000
./srg16 -x -g
./srg16 -i 57904626 -g
./realize 9478 2d72 f733 2deb 8159 22e4 07ae
```

The final command prints `SRG(16, 10, 6, 6)`. The parameterized tools support `--help` apart from the two fixed censuses.
The parallel tools use the allowed CPU count by default. Use `-j 1` for one
worker or `-j 32` to request 32. Small jobs use fewer workers.

## What counts as a word or a group

At order n, the word is an entire N-bit integer with N = 2^n, padded with
leading zero bits. Position zero is the least significant bit. Read n bits
from i, wrapping around at N, with bit i as the low bit of the result j.
Each position contributes an arrow from i to j. The graph search rejects
any word with a loop. It forgets orientation and merges repeated edges,
including both arrows of a two-cycle. With `srg16 -d`, two distinct layers
may not use the same unordered edge. In all modes every layer is a whole
word. Selecting individual cycles would define a different search.

A group is an unordered set of distinct words. Rotations count separately
when they change the integer. The output order within a group follows the
search. The first field of a normal `srg16` row is a decimal graph index,
followed by hexadecimal integers. With `-x` the index is omitted.

## Main result

The earlier eight-word example has index 3086311584. It has exactly 101
minimum groups of size eight. The following group uses a different labeling
(index 57904626) and reaches the global minimum of seven.

```text
0x9478 0x2d72 0xf733 0x2deb 0x8159 0x22e4 0x07ae
```

| Exhaustive count | Value |
|---|---:|
| Labeled graphs with the requested parameters | 10,897,286,400 |
| Graphs realizable with any number of layers | 180,623 |
| Graphs realizable with at most six layers | 0 |
| Graphs realizable with seven layers | 280 |
| Distinct seven-word groups | 446,594 |
| Groups containing zero, one, or two de Bruijn words | 439,920 / 6,615 / 59 |
| Smallest and largest number of distinct edges shared across layers in a seven-word group | 17 / 32 |

The result is a computational exhaustion under the stated rules. All seven-word
groups use overlapping edges. The strict edge-disjoint variant fails for
every group size. The search excludes six or fewer layers even with overlaps.
Enumerating all 65,536 integers gives the following distribution among
loopless words. At seven layers even the smallest possible sum of individual
edge counts is 11 + 6 × 12 = 83. The graph has only 80 edges.

| Distinct undirected edges in one word | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---:|---:|---:|---:|---:|---:|
| Loopless words | 1 | 15 | 193 | 1,687 | 8,084 | 13,474 |

## Search and reproducibility

By default `srg16` searches indices [0, 1000000) with a cap of eight
words. It prints the shortest answer and breaks ties by index. The summary
on stderr counts labelings. An empty successful search returns status zero
and no rows. The reported count of graphs coverable with overlaps is
independent of the word cap and of the optional disjointness filter.

| Option | Effect |
|---|---|
| `-b B -e E` | Search the half-open interval [B,E). Decimal and 0x integers work. |
| `-i I` | Search just index I. |
| `-x` | Use the original labeling and omit the index from stdout. |
| `-m K` | Test up to K words by iterative deepening. The first successful depth is optimal for the labeling. |
| `-a` | Print one shortest group per successful labeling. |
| `-g` | Print every shortest group for every successful labeling. |
| `-c` | Suppress rows. Combine with `-g` to count groups without storing them. |
| `-d` | Forbid shared edges between words. |

The full minimum search can be repeated with these commands.

```sh
./srg16 -j 0 -m 7 -a -e 10897286400 > best.txt
cmp results/best.txt best.txt
./srg16 -j 0 -m 7 -g -e 10897286400 > seven.txt
cmp results/seven.txt seven.txt
```

The first run can be split at arbitrary index boundaries. Concatenate files
in ascending range order. For the second run it is much faster to expand
only the successful indices already found in the first run.

```sh
python3 -B tests/catalogue.py --expand > seven.txt
cmp results/seven.txt seven.txt
python3 -B tests/catalogue.py > counts.tsv
cmp results/counts.tsv counts.tsv
```

`results/ranges.tsv` contains the separate range totals from the full scan.
`results/best.txt` contains one witness per successful labeling.
`results/counts.tsv` lists the number of minimum groups at each such index.
`results/seven.txt` contains all 446,594 groups.
`results/original-eight.txt` contains all 101 minimum groups for the original
labeling. To check a single row from the seven-word catalogue, run
`head -n1 results/seven.txt | cut -d' ' -f2- | ./realize`.

`make check` tests the executables and compares parallel and serial output.
`make check-full` adds the complete order-seven partition search and target
reconstruction through 1,024 bits. `make verify-results` independently
reconstructs the labeled graphs and the cyclic windows for all recorded
minimum groups. It checks every distinct graph's degree and common-neighbor
counts, group uniqueness, and that every union equals its intended graph.
The full 10.9 billion labeling search requires the explicit command above.

### Why the graph indexing is exhaustive

The complement of an SRG(16,10,6,6) has parameters (16,5,0,2). In the
complement, fix vertex 0. Its five neighbors are independent. Each other
vertex is adjacent to exactly two of those five. Each pair of the five
shares vertex 0 and exactly one other vertex, so the ten remaining positions
correspond bijectively to the ten pairs. Two pair vertices sharing a
singleton cannot be adjacent because that would form a triangle. Each
pair vertex needs three further neighbors, and exactly three pairs are
disjoint from it. This forces the rest of the graph.

There are therefore binom(15,5) × 10! labeled graphs. For efficient code,
give the five singletons the labels 1, 2, 4, 8, 15 in order. A pair's label
is the XOR of its two singleton labels. In the desired graph two labels
are adjacent when their XOR has population count 2 or 3. The index is
multiplied by 982451653 modulo 10897286400 to scatter related jobs.
These numbers are coprime. The quotient and remainder on division by 10!
choose the singleton subset and pair permutation. The C program enumerates
subsets by increasing mask and uses successive quotient/remainder steps
to select and remove pair labels.

### Why the cover test is exact

Two adjacent windows share three bits. Forward and backward filters remove
directions lacking a possible predecessor or successor. If both directions
of an edge disappear, no cover exists. For every remaining target the
program walks all eight three-bit starting states and retains only walks
that return to that same state after 16 steps. This enumerates all legal
cyclic words, including short-period words. Their edge union is the largest
realizable subgraph. If it misses even one edge, the labeling fails.

For each required edge, the solver indexes its candidate words and the
union of all edges appearing alongside it. Choosing a rare edge and
removing that entire union from a temporary mask gives a lower bound
by packing edges that require distinct words. The branch step tries every
candidate covering the chosen edge. Later siblings exclude previously
tried choices for that pivot. This assigns each set to exactly one branch.
Iterative deepening starts at five since a word supplies at most 16 edges.

## Additional searches

| Program | Scope |
|---|---|
| `groups` | Regenerates all 1,936 single-cycle 32-bit de Bruijn machines, then enumerates maximal groups with pairwise disjoint undirected masks. `-m 6` reproduces the original Python output. `-c` just counts. |
| `realize` | Checks a word overlay, reports raw directed degrees with `-d`, or reconstructs a target graph from hex adjacency rows with `-t`. Supports orders 2 through 10. |
| `partitions` | Searches complete bipartite covers in which every directed crossing arc occurs. Searches normalized truth tables at orders 3 through 8 or single changes at orders 3 through 12. |
| `census` | Enumerates all 610,182 nonempty loopless labeled unions on eight vertices. This small search runs serially. |

```sh
./groups -j 32 -m 6 > groups.txt
./realize -n 5 -d 55555555 aaaaaaaa
./realize -t 5a a5 5a a5 a5 5a a5 5a | ./realize -n 3
./partitions -n 6
./partitions -n 7
./partitions -n 8 -b 0 -e 1000000
./partitions -n 12 -s
./census
```

For `realize -t`, row i has bit j set if vertices i and j are neighbors.
The target must be symmetric and loopless. Forward and reverse propagation
carry sets of initial states through all positions. A transition belongs to
some cyclic word exactly when its prefix and suffix have a common seed.
The program traces witnesses and verifies their windows before printing
a cover. It returns 1 for an impossible graph and 2 for invalid input.
It does not minimize the number of words. In raw degree mode, identical
arrows and loops count separately.

For `partitions`, the color of a label is its lowest bit XOR its highest
bit XOR g evaluated on its middle n−2 bits. A bit of g is addressed by
the integer value of those middle bits. Consecutive windows must cross
the cut, fixing the one new bit. Starting with each possible n−1-bit state,
one full lap must return that state. Successful g values are printed as
hex integers. Fixing g(0) = 0 removes the color exchange, so candidate
index i corresponds to g = 2i. Single-change mode prints bit positions
whose flip preserves closure in the parity table defined by binomial
coefficients of (1+x)^(n−1) modulo two. The complete order-seven scan
found only 0x33cc33cc. Order eight has 2^63 candidates. Use bounded
ranges there.

## Ownership and performance

Each worker has an explicit instance. No search data has static or
thread-local storage duration. The C source uses no atomics, mutexes,
shared work counter or OpenMP runtime. Workers never share graph masks,
including for reading. The 32-bit group search copies the compatibility
matrix once per worker. The target solver copies the input rows and assigns
whole 64-seed planes. The coordinator joins the pthreads before reading
their output. Path selection, output, and small input checks run serially.

The 16-bit solver uses two 64-bit limbs per edge set and reserves about
3 MiB per worker for candidate data. The general solver handles larger
words in 64-bit limbs. At 1,024 vertices its propagation storage is about
64 MiB total, plus input copies and output. Output modes that list groups
buffer the results until workers join. For large searches use `-c` or split
the range. In particular `-g` at a high word limit may generate very large
outputs.

On the test host with nine available logical CPUs, GCC 14.2 and
`-O3 -march=native`, these were median wall times over three runs.

| Command before adding -j | 1 worker | 9 workers |
|---|---:|---:|
| `./srg16 -m 7 -e 10000000` | 1.652 s | 0.249 s |
| `./groups -m 6 -c` | 0.433 s | 0.075 s |
| `./partitions -n 7 -e 50000000` | 1.151 s | 0.178 s |

The exhaustive seven-word scan used eight workers in 55 ranges and took
272 seconds. Performance depends on CPU features and the distribution of
hard instances. Timings are local measurements.
