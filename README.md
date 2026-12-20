# Cyclic windows and strongly regular graphs

What graphs can you build by superimposing the outputs of the de Bruijn
machine when its inputs can be arbitrary cyclic binary words?

At order $n$ each layer is one $N=2^n$ bit word. Position $i$ points
to the integer read from the $n$ consecutive bits starting at $i$, low
bit first, wrapping at $N$. A de Bruijn word makes this map a permutation.
Other words can have repeated targets. We reject a layer if it contains
a loop, forget direction and merge repeated edges. Unless specified,
different layers may share edges. The numbering of the vertices matters.

**Research draft 1.3** includes the [PDF](cyclic-window-algebra-1.3.pdf),
the [mathematical source](cyclic-window-algebra.md), twelve C17 programs,
Python cross-checks and the finite catalogues. This work has not been
independently peer reviewed. No claim of publication priority is made.

## Quick start

On Linux with GNU Make, GCC and Python 3.10 or later, run

```sh
make -j
./exception
make check-families
```

The first executable reconstructs the order-13 minimum cover. The last
command regenerates the large seed and checks the finite examples in
Sections 16–18. Run `make check-full verify-results` for the wider test
suite and the archived 16-bit catalogue.

## Research history

The annotated tags reproduce the original source archives. Each import
commit records the SHA-256 digest of its archive. Git dates mark the
imports. The four snapshots capture the following stages of the work.

| Tag | Main addition |
|---|---|
| `v1.0` | Minimum covers of the 16-vertex graph and the seven-word catalogue |
| `v1.1` | General cyclic window algebra and direct constructions |
| `v1.2` | Order-13 counterexamples and exact sparse verification |
| `v1.3` | Infinite families, proofs and finite certificates |

Use `git diff --stat v1.2 v1.3` to see which files changed in the last
research round.

## Origin and contributions

**Juuso Alasuutari** initiated and supervised this investigation. His
interest in de Bruijn sequences led him to iterate the window map and
look for groups of rotated words with no unordered edge in common.
He asked whether superimposing the cycles could produce a strongly
regular graph, then suggested allowing arbitrary fixed-width integers.
We keep his name *de Bruijn machine* for the original idea and use
*cyclic window map* for the mathematical function. Page 2 of the PDF
walks through an eight-bit example.

**ChatGPT (OpenAI) performed all the mathematical work for this
investigation**, including the formulations, constructions, proofs,
searches and computational checks. ChatGPT also wrote the report
and the accompanying research programs. The report credits earlier
work where used.

## The order-13 example belongs to an infinite family

Let $r$ be a sufficiently large power of two and put

$$
n=2^{r-1}+r+1,\qquad N=2^n.
$$

Two changes to the Pascal table give a numbering of $K_{N/2,N/2}$
in which exactly **three** seeds fail to close after one lap. They
form one 3-cycle. Their $3N$ proposals are impossible as arrows of
legal words, yet every one of the $N^2/4$ unordered edges is available.
The key is that no two failed proposals are reverses of one another.

Section 16 derives both changed addresses from windows on two related
trajectories. At $r=4$ the construction gives exactly 10 and 1,210,
including the original moving triple. The finite certificates cover
$r=4,8,16$ separately. The asymptotic proof does not identify a
threshold connecting them to all subsequent powers of two.

| Window width | What the verifier checks |
|---:|---|
| 13 | All six paths of interacting exchanges, the complete return permutation and coverage. A separate C check reconstructs the words. |
| 137 | The 4,078 distinct exchange endpoints and an exact check for missing unordered pairs. |
| 32,785 | The 1,048,558 distinct exchange endpoints and a sufficient test on 296,588 arrows between residues, with no reciprocal pair. |

For a single command run `make check-families`. To inspect the checks
individually, use

```sh
make residues
./residues | cmp - results/family32785.txt
python3 -B family.py
python3 -B quartet.py -p128
python3 -B quartet.py -p256
python3 -B template.py --blocks --multiple
```

* `residues.c` regenerates the [large seed](results/family32785.txt)
  by a deterministic local search with packed masks. Its search state
  belongs to one instance.
* `family.py` verifies that seed independently. At the two larger
  orders the number of distinct endpoints after reduction modulo
  $2^{61}-1$ reaches a proved upper bound for the full integers.
  A projection cannot increase the count, so this is an exact check.
  No $2^{32785}$-bit word is materialized.
* `quartet.py` and `template.py` check the other constructions in
  Sections 17 and 18. The general theorems use proofs in addition to
  the finite calculations.

To print both changed addresses at the largest verified order, run

```sh
python3 -B - <<'PY'
from pathlib import Path
from family import Family
p, x = Path("results/family32785.txt").read_text().split()
f = Family(16, int(p), int(x, 16))
print(hex(f.t), hex(f.u))
PY
```

## Try the order-13 counterexample

```sh
make -j
./exception
./pascal -an13 -f10 -f1210
python3 sparse.py -n13 -m -u 10 1210
```

All **16,777,216 undirected edges** of one numbering of
$K_{4096,4096}$ can be covered, even though **24,576 directed arrows**
are impossible. The graph is strongly regular with parameters
$(8192,4096,0,4096)$. This is a complete bipartite graph. The mathematical
question is which numberings and which groups of whole words can realize it.

For a reproducible description let bit zero be the least significant bit.
The following C expression gives the side of label `x` in the cut.

```c
unsigned t = (x >> 1) & 2047u;
unsigned side = (unsigned)__builtin_parity(x & 0x1111u) ^ (t == 10 || t == 1210);
```

The first 12 bits of a word are its seed. Once the seed is given,
requiring an arrow to cross the cut fixes the next bit at every step.
After 8,192 steps the seed must return to itself. Just three seeds
fail, forming the cycle $1264 \to 1508 \to 1504 \to 1264$.
Every possible crossing arrow has one candidate seed. No unordered
edge has both directions assigned to failing seeds.

There are exactly **123** covering groups for this cut. The **unique
minimum** contains 4,088 words. Omit the three failing seeds and five
others, 228, 244, 480, 485 and 501. Section 10 proves optimality using
only 19 remaining candidates. To reproduce the actual integers and check
the certificate, run

```sh
./exception --words > cover.hex
./construct -n13 -f10 -f1210 > legal.hex
python3 omit.py
```

The first file contains the minimum group. The second contains all
4,093 legal words. Both are in increasing seed order, one hex integer
per line. The standalone `exception.c` also works with just
`cc -O3 -std=c17 exception.c -o exception`. It reconstructs the words,
rereads their cyclic windows and checks the full undirected edge count.

## A construction for every order from eight upward

For label $x$, XOR the bits at the odd entries of Pascal row $n-1$.
This is the Pascal cut. Changing table address $t$ toggles that color
for each of the four labels whose middle $n-2$ bits equal $t$.

**Flip either $2^{n-3}$ or $2^{n-3}-1$ individually.** Every seed
closes and every directed crossing arrow occurs. Section 12 gives the
proof, including the finite checks through order 64. Its key step is
that intersecting exchanges form paths of three edges. Their products
cancel over eight aligned blocks.

```sh
./construct -n8 -f32 | ./realize -n8
./construct -n8 -f31 | ./realize -n8
./construct -n16 -f8192 -S0x1234 > one.hex
python3 sparse.py -n1024 --central
```

The first two commands each print `SRG(256, 128, 0, 128)`. The third
constructs a single 65,536-bit word. The last checks closure for a
word length of $2^{1024}$ bits without materializing the word.
For arbitrary $k$ changes, `sparse.py` decides bidirectional coverage
and, with `-u`, counts missing unordered pairs in time polynomial in
$n$ and $k$. The compressed permutation retains only moved seeds.
This decision algorithm does not optimize the size of a cover.

## What the report establishes

| Sections | Result |
|---|---|
| 1–3 | Exact recognition by recovering all arrows that occur on closed walks. A construction using the two endpoint bits gives free choices of edges within four classes. The linear identities for directed counts do not guarantee integer realizability. |
| 4–5 | The Pascal cut is the unique affine solution for $n\ge3$ up to exchanging sides. For cuts where flipping either endpoint bit changes color, omission is an independent-set problem on seeds. The unrestricted classification through 64 vertices includes unequal candidate sides. |
| 6 | An obstruction under XOR-invariant numberings and a 187-word witness for the primitive SRG(256,225,196,210). A second numbering misses 5,650 edges even using every legal word. |
| 7–9 | For independent edge deletion probability $q$ with $q\sqrt N\to c$, fixed-label success tends to $\exp(-c^2/2-2c^4)$. If vertex numbering is free, the worst-case guaranteed missing-degree threshold has exponent $3/4+o(1)$. Deleting one edge always works for $n\ge3$. |
| 10 | An exhaustive search over every two-entry modification at order 13 separates undirected and bidirectional coverage. Reflection can also destroy coverage. |
| 11–12 | Nonlinear solutions at every order $n\ge8$. At least $\Omega(N/(n\log n))$ individual entries can vary independently for large $n$. These give many numberings of the same abstract graph. |
| 13 | Exact computation for a short list of table changes using permutations and XOR translations on power-of-two intervals. |
| 14 | Of the $2^d$ Pascal words, $d=n-1$, at most $a_d$ can be omitted, where $\log_2 a_d=d-\Theta(d/\log d)$. Thus the minimum needs a fraction tending to one. The estimate extends to many nonlinear cuts. |
| 15 | Restrictions on cuts outside the endpoint condition. |
| 16 | An infinite family containing the original pair. With more changes one can obtain $N^{1-o(1)}$ moving seeds while keeping every edge. At least $2^{\Omega(N/n^2)}$ cuts can preserve a single moving triple. |
| 17 | Four changes give a single moving triple at $n=3p+1$ for every sufficiently large power of two $p$. |
| 18 | An explicit 128-bit template gives two moving triples with just two changes at every $n=2^{11+6t}$ for integers $t\ge0$. |
| 19 | Reproduction instructions, interpretation of the catalogues and open questions. |

## Reproducing the nonlinear searches

```sh
./pairscan -j8 | diff -u results/undirected13.txt -
python3 -B tests/check13.py
./localcuts
./partitions -n7 -u
./partitions -n10 -k3 -u | wc -l
./pascal -n15
python3 -B tests/central.py
python3 -B tests/reproduce.py
```

| Order-13 double flips | Count |
|---|---:|
| Tested | 2,096,128 |
| Both orientations of every crossing edge available | 94,017 |
| Undirected coverage only | 62 |
| Some undirected edges impossible | 2,002,049 |

The 62 examples all have three moving seeds. Their minimum covers range
from 4,081 to 4,090 words. [The list](results/undirected13.txt) gives
both addresses and the number of moving seeds. [The optimizer output](results/minimum13.txt)
gives the exact minimum, multiplicity and one omission set for each.
The search makes no assertion about the smallest order for this phenomenon.

* `pairscan` uses private masks and inverse permutations per worker. It
  tests every pair, rejecting on a forced seed, an edge-count bound or
  a reciprocal pair of impossible proposals. The output is deterministic.
* `pascal` computes exact minima for orders 2–15. Use `-n` to choose an
  order. The default scans 2–13. Repeated `-f` options select distinct
  table changes at a specified order up to 13. `-a` prints every optimal
  omission set. This solver uses a branch-and-bound clique search.
* `construct -f T` emits all closed words, including when their union
  is incomplete. `-S SEED` selects the first $n-1$ bits and also works
  without changes. Exit status 1 means no selected seed closes. The
  separate `-s` option takes Pascal kernel coefficients. Either kind of
  single-word request avoids quadratic output.
* `localcuts` tests partial colorings without assuming balance through 64
  vertices. The `cuts` program supplies the remaining exact seed test.
* `tests/check13.py` rechecks every exception with the compressed algorithm
  and the C optimizer. `tests/central.py` reconstructs the small proof
  cases and also checks selected high orders. `tests/reproduce.py` is an
  optional exhaustive replay of the small multi-entry counts in Section 10.
* `make check-full` includes the order-13 pair search, the order-seven
  table search, the central-switch checks, the finite family certificates
  and the exact Pascal minima.
  `make verify-results` independently checks the earlier 16-bit catalogue.
  The 10.9 billion labeling search and the optional multi-entry replay
  have separate commands.

To rebuild the included PDF run `make pdf`. This optional target uses
Pandoc, XeLaTeX with Latin Modern, DejaVu Sans and DejaVu Sans Mono,
Python with PyMuPDF and ReportLab, and the Debian DejaVu font paths.
The numbered chapters in the Markdown report supply the body.
The scripts in `docs/` generate the cover and linked contents.

## General target analysis and examples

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
  large orders. The direct constructions are serial.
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

The final command prints `SRG(16, 10, 6, 6)`. Use `--help` for options on the parameterized tools.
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

## Exhaustive minimum for SRG(16,10,6,6)

The earlier eight-word example has index 3086311584. Its [catalogue](results/original-eight.txt) includes all minimum groups for that numbering. It has exactly 101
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

## Reproducing the 16-bit search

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
| `partitions` | Searches complete bipartite covers in which every directed crossing arc occurs. Searches normalized truth tables at orders 3 through 8 or `-k K` changes at orders 3 through 12, up to $2^{63}$ candidates. Use `-u` for undirected coverage. |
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
bidirectional coverage requires a return to the same state after one lap. Successful g values are printed as
hex integers. Fixing g(0) = 0 removes the color exchange, so candidate
index i corresponds to g = 2i. Single-change mode prints bit positions
whose flip preserves closure in the parity table defined by binomial
coefficients of (1+x)^(n−1) modulo two. The complete order-seven scan
found only 0x33cc33cc. Order eight has 2^63 candidates. Use bounded
ranges there. Under `-k K` candidates include address zero and are ranked
lexicographically as increasing K-tuples. Output is decimal addresses.
Under `-u` a nonclosing seed is allowed unless it loses an undirected edge
together with another nonclosing proposal, possibly its own.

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

In the earlier baseline run with nine available logical CPUs, GCC 14.2 and
`-O3 -march=native`, these were median wall times over three runs.

| Command before adding -j | 1 worker | 9 workers |
|---|---:|---:|
| `./srg16 -m 7 -e 10000000` | 1.652 s | 0.249 s |
| `./groups -m 6 -c` | 0.433 s | 0.075 s |
| `./partitions -n 7 -e 50000000` | 1.151 s | 0.178 s |

The exhaustive seven-word scan used eight workers in 55 ranges and took
272 seconds. Performance depends on CPU features and the distribution of
hard instances. Timings are local measurements.
