# Cyclic windows and strongly regular graphs

A cyclic word of length $N=2^n$ assigns one arrow to each position by
reading the next $n$ bits, starting with that position. How much freedom
does a union of whole words have? The central distinction is between
counting arrows, checking whether an arrow can occur, and choosing a
small group of words to cover a graph. They have different answers.

## Results at a glance

* **Infinite families.** Section 16 extends the exact order-13
  example to orders $n=2^{r-1}+r+1$ for sufficiently large powers of
  two $r$. Two table changes suffice. A simultaneous construction
  gives $N^{1-o(1)}$ moving seeds while preserving every edge.
  Sections 17 and 18 give two other infinite families, including
  an explicit template with six moving seeds.
* **Exact recognition.** The realizable graphs on fixed labels are the
  fixed points of a computable interior operator. A complete family of
  edge implications and an exact integer formulation follow.
* **Free choices.** For $n\ge4$, requiring every edge across four classes
  defined by the two endpoint bits leaves every within-class edge free.
  The same construction yields a proof of all linear identities for
  directed counts. Local conservation alone can be wrong by a whole lap.
* **Complete bipartite targets.** Among cuts given by an affine function
  of label bits, the unique solution for $n\ge3$ is the Pascal cut, even
  with one orientation per edge. There is a closed form for every legal
  word. Nonlinear cuts give additional solutions at 64 vertices and
  at every order $n\ge8$. At every such order either central address,
  $2^{n-3}$ or $2^{n-3}-1$, may be switched individually. Section 12
  proves this by classifying the pairs of exchanges that interact.
* **A separation at order 13.** Flipping two Pascal entries leaves
  24,576 crossing arrows impossible. All 16,777,216 undirected edges
  can still be covered. There are exactly 123 covers and a unique
  minimum of 4,088 words. Section 10 gives a short certificate.
* **Independent changes.** At least $\Omega(N/(n\log n))$ entries
  can be switched independently for all sufficiently large $n$.
  For any list of $k$ changes, even interacting ones, both coverage
  questions are decidable in time polynomial in $n$ and $k$.
* **The cost of covering a cut.** Among $2^d$ Pascal words, the maximum
  number that one can omit is $2^{d-\Theta(d/\log d)}$, where $d=n-1$.
  A large family of nonlinear cuts shares this asymptotic behavior.
* **XOR symmetry.** An independence-number obstruction excludes two
  infinite families of parameters under XOR-invariant numberings.
  A different family gives a verified 187-word cover of an
  $\operatorname{SRG}(256,225,196,210)$.
* **How rare are overlays?** Delete each edge independently with
  probability $q$. On fixed labels, if $q\sqrt N\to c$ the probability
  of realizability tends to $\exp(-c^2/2-2c^4)$. Near this scale,
  checking the immediately adjacent windows suffices with high probability.
* **Changing the numbering.** The maximum missing degree for which
  every abstract graph is guaranteed some good numbering has exponent
  $3/4+o(1)$. In particular, complements of square rook graphs work for
  all sufficiently large power-of-two side lengths.

* **Simple graph identities.** At every order from 3 up, removing any
  one edge from the complete graph works. This gives a full-dimensional
  affine hull after merging repeats.

These are mathematical arguments and reproducible finite computations.
They do not establish priority in the literature. All positive results
assume that different layers may share edges except where disjointness
is explicitly addressed. The accompanying source includes the proofs
in Markdown, C17 tools and independent checks.

## How the question arose

Juuso Alasuutari was exploring binary de Bruijn sequences when he
started following a particular map on their positions. Read a window
of bits at the current position. Interpret it as an integer. Go to
the position with that number and repeat. He called this the
**de Bruijn machine**. We keep that name for the original idea and
use *cyclic window map* for the function studied here. These are local
names. A de Bruijn graph instead records the overlap between successive
strings.

The distinction is visible in eight bits. Take the integer `0x17`,
padding it to eight bits, and read three bits at a time, low bit first.

| Position | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Bit | 1 | 1 | 1 | 0 | 1 | 0 | 0 | 0 |
| Destination | 7 | 3 | 5 | 2 | 1 | 0 | 4 | 6 |

Starting at zero gives the cycle $(0,7,6,4,1,3,2,5)$. Every
three-bit value occurs once, so every position has exactly one
incoming arrow. In general a de Bruijn word gives a permutation,
possibly with several cycles. Rotating the word changes which
positions emit the arrows.

Alasuutari had found groups of rotated words whose cycles shared
no unordered edge. What happens if you draw all their edges on the
same numbered vertices? Could this produce a **strongly regular graph**,
where every vertex has the same degree and the number of common
neighbors of two distinct vertices depends only on whether they
are adjacent?

He then proposed a broader experiment. Keep the circular reading rule
but allow **any** integer of the prescribed width. In an alternating
word, for example, half the positions point to one value and half to
another. Could such uneven layers together make a regular graph?
This led to the distinction between an arrow that no permissible
word can supply and an edge that can still be supplied in reverse.
Section 10 gives a concrete example. Section 16 explains why the
phenomenon persists at arbitrarily large orders.

For an earlier example of Alasuutari's work with binary sequences,
see his [order-five sequence data and Python code](https://gist.github.com/imaami/a371c3bbbc9119f067f3d531de928af0).
The [SageMath reference](https://doc.sagemath.org/html/en/reference/combinat/sage/combinat/debruijn_sequence.html)
gives the standard sequence definition.

## Contributions and status

**Juuso Alasuutari** initiated and supervised the project. He supplied
the original machine idea, the motivating observations and code,
posed the strongly regular graph question, and directed the successive
investigations.

**ChatGPT (OpenAI) performed all the mathematical work for this
investigation.** This includes the formulations, conjectures,
constructions, derivations, proofs, searches, and computational
verification. ChatGPT also wrote these notes and the accompanying
research programs. Established results used from the literature
remain attributable to the authors cited. This is a research draft.
The arguments and computations have not undergone independent peer
review, and no claim of priority is made.

# 1  The algebra of supports and of exact layers

Let $n\ge2$, $N=2^n$, $M=N/2$. Each whole word is an $N$-bit integer.
At position $i$ read the cyclic $n$-bit window
$W_i=\sum_{r=0}^{n-1}2^r w_{(i+r)\bmod N}$. Draw the arrow $i\to W_i$.
Positions are fixed numerical labels. Rotation can change the graph.
We distinguish three questions.

* **Directed counts** add word matrices with multiplicity.
* **Directed support** asks which arrows occur at least once.
* **Simple graph support** rejects self-loops, forgets direction and
  merges repeated edges, including the two arrows of a two-cycle.

Unless stated otherwise, different layers may overlap. We include the
empty union for the algebra. If a positive number of words is required,
exclude the empty graph.

## An exact interior operator

Let $D_i$ be a set of allowed labels at position $i$. Use $M$ states
at each time. Choosing $x\in D_i$ takes the transition

$$
x\bmod M\longrightarrow \lfloor x/2\rfloor.
$$

The end of one transition is precisely the low $n-1$ bits of the next
window. Hence one-lap walks returning to **their own** starting state
are in bijection with legal words. To recover the word, use the low bit
of each chosen label. The overlap equations recover all other bits,
including across the last window.

Let $T_i$ be the Boolean transition matrix in row-source convention.
A proposed $x\in D_i$ is supported exactly when

$$
(T_{i+1}\cdots T_{N-1}T_0\cdots T_{i-1})
 [\lfloor x/2\rfloor,x\bmod M]=1.
$$

Call the resulting domain $R(D)$. In the C solver, prefix and suffix
products carry bitsets of possible start and finish states. A nonempty
bitwise intersection at the transition checks that the two states can
agree. This computes **all** supported arrows at once. For dense inputs
the work is $O(N^2\lceil M/64\rceil)$ operations on 64-bit masks, with
$O(NM\lceil M/64\rceil)$ masks of storage. No list of $2^N$ words
is required. The implementation uses orders 2 through 10.

For a simple graph $G$, input both orientations of each edge and set

$$
I(G)=R(G)\cup R(G)^{\mathsf T}.
$$

**Theorem.** $I(G)$ is the unique largest realizable subgraph of $G$.
Indeed every legal word has all its edges there. For each surviving
edge, take any one word witnessing it. Their union is exactly $I(G)$,
since every arrow of a witness also survives.

Consequently $I$ is contractive, monotone and idempotent. The realizable
graphs are the fixed points. They form a lattice under edge inclusion,
with join by ordinary union and meet by $I(G\cap H)$. Deleting an edge
can force further deletions. The same statements hold with $R$ for
directed domains. Requiring pairwise edge-disjoint layers changes the
question, since then two independently obtained witnesses may conflict.

## All implication rules

Let $e$ be a possible unordered edge and $F$ a set of other unordered
edges. A rule $e\Rightarrow\bigvee_{f\in F} f$ holds in every overlay
if and only if removing $F$ from the complete graph blocks the return
path in the formula above for **both** orientations of $e$. A single
surviving word would refute the rule, and a union containing $e$ must
include some such word. Conversely if $G$ fails, choose an uncovered
$e$ and let $F$ be the nonedges of $G$. This gives a violated rule.
Thus these rules are a complete Boolean description. Greedily restore
edges of $F$ while the obstruction persists to find an inclusion-minimal
explanation. Its size need not be minimum.

For example, at $n\ge3$, $\{0,1\}$ requires $\{N-1,2\}$ or
$\{N-1,3\}$. If $1\to0$ occurs, its predecessor is $0\to0$ or
$0\to1$, and the loop is forbidden. So $0\to1$ occurs in either case.
Its predecessor gives the two alternatives.

## Integer counts and minimum layers

For exact multiplicities, duplicate the time-expanded transition graph
once per initial state $s$. In copy $s$ allow a nonnegative integral flow
of size $m_s$ from $(0,s)$ to $(N,s)$, with conservation at every other
vertex and zero other boundary flow. Write $A_{i,x}$ for the sum of the
flows through choice $x$ at phase $i$ across all copies.

This is an exact extended formulation. Every word gives a unit path.
Conversely a positive integral flow can be decomposed by following and
subtracting unit paths until empty, since time strictly increases.
For prescribed counts fix $A$. For a target graph allow just its arrows
and impose $A_{i,j}+A_{j,i}\ge1$ on every edge. Minimizing $\sum_s m_s$
then finds the minimum layer count. Repetitions cannot help a minimum
support cover. If different layers must be edge-disjoint, an upper bound
of one on that same sum would also ban a two-cycle *inside* a single
layer. One must distinguish those cases, for example by indexing
binary selection variables by legal words.

Equivalently, give the transition at $(i,x)$ a formal weight $z_{i,x}$
and use ordinary matrix multiplication. The trace of the product is
the generating polynomial of legal **single** words. In its $m$th power
the coefficient of $\prod z_{i,x}^{A_{i,x}}$ counts ordered decompositions
into $m$ words. Identifying opposite variables and making each variable
idempotent records simple edge unions. The first power in which a target
monomial occurs is its minimum cover size. This identity is exact, though
fully expanding it can be exponential.

The separate copies in the flow formulation are essential. Dropping
them leaves precisely local conservation, which allows walks that
return only after several laps. The linear section gives an obstruction
at every order $n\ge3$.

## A practical weighted search

Fix an uncovered pair. For each of its two orientations, fix that
transition and find the maximum weight path through the remaining
$N-1$ phases back to its starting state. Give weight one to each arrow
whose unordered pair is still uncovered and zero to all other allowed
arrows. This replaces Boolean OR by maximum and path concatenation by
addition, with an unreachable sentinel. A single traceback bit per
state and phase suffices because every state has only two possible
incoming labels. Each trial costs $O(N^2)$ elementary operations.
The two orientations compete on score. An unreachable pair certifies
impossibility since the permitted graph remains unchanged.

This is the `realize -W` mode. One word can score twice for a two-cycle.
Thus it covers at least half the maximum possible number of new distinct
edges among words containing the chosen pair. This local guarantee
gives no optimality claim for the full group. On the 256-vertex example
below, this reduced the verified cover from 2,372 to 187 words.

# 2  A universal construction with four classes

Write $N=2^n$, $d=n-1$, $n\ge4$. For labels $x$ define
$L(x)=x\bmod 2$ and $H(x)=\lfloor x/2^d\rfloor$. Reduce labels modulo
$N$. Let $B$ join every two vertices for which $(H,L)$ differs. It is
the complete four-partite graph with parts of size $N/4$.

**Theorem.** Every directed graph containing both orientations of $B$ can be
realized as the union of complete cyclic-window layers. In particular every
simple undirected supergraph of $B$ is realizable. The graph $B$ itself is
an $\operatorname{SRG}(N,3N/4,N/2,3N/4)$.

**Proof.** Fix any prescribed arrow $i\to j$. Index bits relative to $i$,
so $s[t]$ is the bit at position $i+t$ modulo $N$. Put $j$ in $s[0]$
through $s[d]$, low bit first. We will force every other arrow across $B$.
A row $t$ succeeds if either $s[t]$ differs from $L(i+t)$ or $s[t+d]$
differs from $H(i+t)$.

Partition the offsets 1 through $N-1$ into $d$ progressions with step $d$.
Within each progression beginning at $r\in\{1,\ldots,d\}$, choose a switch
$k\in[1,N-n]$ in the same progression where

$$
H(i+k)=L(i+k+d).
$$

For rows $t$ through $k$ in that progression, set $s[t+d]=1-H(i+t)$.
For all later rows $t$ in the progression, set $s[t]=1-L(i+t)$.
The assignments agree at their only overlap $s[k+d]$. They exactly fill
the free bits of the progression, starting with $r+d$. No prescribed bit
changes. Every noncentral arrow now belongs to $B$.

Switches always exist. For even $n$, $d$ is odd. The first three possible
offsets $r,r+d,r+2d$ lie in $[1,N-n]$ because $3d\le N-n$.
Their $L(i+t+d)$ values alternate. Their $H(i+t)$ values change at most
once since $2d<N/2$. Hence equality occurs at least once. For odd
$n\ge5$, $d$ is even, so the desired $L(i+t+d)$ stays constant.
The allowed interval of offsets contains at least $N/2-n$ labels of
each half, in at most two contiguous runs per half. Since
$N/2-n\ge2d-1$, one such run contains at least $d$ consecutive
positions and hence every residue modulo $d$. This proves the switch claim.

Construct one layer for each requested arrow. For a graph containing $B$
these layers have precisely the prescribed union. For a simple undirected
graph one orientation per edge suffices. The construction takes $O(N)$ work
per witness and constant auxiliary storage beyond the output word.

**Consequences.** The $4\binom{N/4}{2}=N(N-4)/8$ unordered pairs inside
parts can be switched on or off independently. This gives at least
$2^{N(N-4)/8}$ labeled simple realizable graphs. For $N=64$ this
guarantees $2^{480}$ labeled graphs. All other pairs remain present.
Moreover the exterior of the window prescribed at $i$ is **independent
of its value**. This observation will let us prove all the linear
identities in the next section.

## A sharp counterexample for minimum degree

Delete the perfect matching $x\leftrightarrow x\oplus2$ from the
complete graph, where $\oplus$ denotes bitwise XOR. These are within-part
deletions, so this numbering of the cocktail-party graph is realizable.
Instead delete $x\leftrightarrow x\oplus(N/2)$. The abstract graph
still has parameters $(N,N-2,N-4,N-2)$. This numbering is impossible.

Indeed choose the unique $a$ with $3a\equiv-8\pmod N$ and let
$b\equiv2a+3$. Then $a$ is even, $b$ is odd, and $\{a,b\}$ remains
an edge. An arrow $a\to b$ forces the next window at $a+1$ to equal
either $\lfloor b/2\rfloor$ or $\lfloor b/2\rfloor+N/2$.
These are precisely $a+1$ and its deleted partner since
$b\equiv2(a+1)+1\pmod N$. Both are forbidden. For $b\to a$ the
identity $a\equiv2(b+1)$ gives the same contradiction at $b+1$.
Deleting only those two disjoint matching edges already suffices.
Thus among thresholds on minimum degree alone, only $N-1$ guarantees
realizability for every numbering.

For $N=64$ take $a=40,b=19$. At vertex 41 both targets 9 and 41 are
forbidden. At vertex 20 both targets 20 and 52 are forbidden.

# 3  Linear laws for cyclic window counts

Let $n\ge2$, $N=2^n$, $k=n-1$ and $h=N/2$. Position arithmetic is modulo
$N$. Read bit zero first. A cyclic $N$-bit word $w$ has window

$$
W_i(w)=\sum_{a=0}^{k} 2^a w_{i+a}.
$$

Its directed matrix has a one at $(i,W_i)$ for each $i$ and zeros elsewhere.
Sum $m$ matrices to get $A$. Multiplicity and orientation matter here. A
loopless word satisfies $W_i\ne i$ for every $i$.

## Theorem

For any fixed positive integer $m$, the entire real affine hull of the
directed sums is defined by one normalization $\sum_x A_{0,x}=m$ and the
following overlap equations for every $i$ and $0\le u<h$.

$$
 A_{i,2u}+A_{i,2u+1}=A_{i+1,u}+A_{i+1,u+h}.                 \tag{1}
$$

For sums of loopless words, add precisely $A_{i,i}=0$ for every $i$.
The two affine dimensions are $N^2/2$ and $N^2/2-N$, respectively.
In either case, integral solutions of the equations are exactly signed
integer combinations of the corresponding word matrices with coefficient
sum $m$. Nonnegative combinations obey additional restrictions.

### Unrestricted proof

Equation (1) counts the same $k$ overlapping bits from two positions.
Summing over $u$ shows that all row sums agree. Regard the individual
matrix entries as functions of $w$. In any row $i$ the indicator basis
for possible windows is interchangeable with the basis of squarefree
monomials $\prod_{a\in S}w_{i+a}$ for $S\subseteq\{0,\ldots,k\}$. This
change of basis works over every field by expansion of the factors
$w_j$ and $1-w_j$. Squarefree monomials on the whole Boolean cube are
independent, as evaluation on subsets gives a unit triangular matrix.

The only repetitions are copies of the same bit subset in different
windows. Each nonempty subset fitting in a window has a unique shortest
containing cyclic arc since $k<N/2$. Every window containing the subset
can be moved one step at a time to the one starting at the first bit of
that arc, without losing the subset. Each step identifies the two copies
by (1), summing over irrelevant bits. The empty subset gives the common
row sum. There are exactly $N2^k$ nonempty subsets, by choosing a starting
position and any subset of the next $k$ bits. Thus the linear span of the
matrices has dimension $1+N2^k$, and fixing the common sum removes one
dimension. Scaling the single-layer affine hull by $m$ gives the hull of
sums, since repetitions are allowed.

### A stronger theorem with forbidden windows

For $n\ge4$ let $D$ be **any** directed domain containing all arrows
between the four different high-bit and low-bit classes in the
construction above. Thus each forbidden arrow $(i,x)$ agrees with $i$
in both endpoint bits. The entire affine hull is given by (1), the
normalization and the individual forbidden zeros. If there are $f$
forbidden arrows, the dimension is $N^2/2-f$. The signed integral
statement holds as well. In particular this applies to loopless words
by taking the $N$ forbidden arrows to be the loops.

The key to the preceding construction is that for a given $i$ the
exterior bits are **independent of the entire prescribed window**.
Thus we can fix them once and test every allowed value at position $i$
without leaving the domain anywhere else. For any arc from $i$ to $i+d$
with $d<k$ we can prescribe its interior and vary the endpoints freely,
by fixing the high bit at $i+k$ opposite to the high bit of $i$. This
includes testing either value of a single bit when $d=0$.

Let $F$ be any linear combination of window indicators vanishing on
legal words. At $d=k$ take its mixed difference in the two endpoint
bits, namely $F_{11}-F_{10}-F_{01}+F_{00}$. Only monomials containing
both bits survive, and all their other bits are inside this arc. Thus
the difference depends just on the prescribed interior. For each
interior at most one endpoint assignment is forbidden. When none is
forbidden the difference must vanish. Otherwise the forbidden indicator
has mixed difference $+1$ or $-1$ on this interior and zero elsewhere.
Subtract a multiple of that indicator to kill the difference. This
affects no other arc of length $k$, counted in steps. The forbidden
indicators are independent by these same differences.

After doing this for every $i$, no span-$k$ monomials remain. Descend
through $d=k-1,\ldots,1$. At each step both surviving endpoints have to
lie in their unique shortest arc, now of span $d$, and every interior
is testable. All mixed differences vanish identically, killing all terms
of that span. Single-bit differences then kill the linear terms. The
remaining constant is zero. This proves completeness and the dimension.

For the loopless theorem at $n=2,3$ the only needed completion facts
are a common exterior for all endpoint settings at $d<k$, and the
same for $d=k$ when the interior differs from the middle bits of $i$.
The verifier `linear.py` enumerates all 16 or 256 words. For each
$i,d$ it retains loopless words remaining loopless under all flips
of those endpoints. Their sets of interior patterns are the full
sets just specified, covering all 4 and 24 required tests respectively.

The proof works modulo every prime as well. In particular the matrix of
flattened legal words has the same rank over every prime field as over
the rationals. For an integer target in its rational span, take the
least positive multiplier giving an integral linear combination. If a
prime $p$ divided this multiplier, choose a full-rank minor invertible
modulo $p$. Solving on this minor gives another multiplier, its absolute
determinant, coprime to $p$. Bézout's identity contradicts minimality.
Hence the multiplier is one. The row sum fixes the coefficient sum.

## What survives after projection

Let $D_x=\sum_i A_{i,x}$ be the raw indegrees. Their complete affine laws,
even for loopless words, are

$$
 \sum_x D_x=mN,\qquad D_{2u}+D_{2u+1}=D_u+D_{u+h}\quad(0\le u<h).
$$

For unrestricted words, setting $A_{i,x}=D_x/N$ gives an affine lift.
The balance matrix is the incidence matrix of the strongly connected
binary shift graph on $h$ states, so it has rank $h-1$. Connectivity
follows by shifting in the desired $k$ bits. The affine dimension is $h$.

For loopless words, any extra indegree identity, after subtracting its
constant, would be a combination of the diagonal indicators on the full
cube. Such an identity is invariant under rotation of the input word.
Consequently the mixed difference at span $k$ must be the same function
of the interior at each starting position. For $n\ge3$ the exceptional
interior varies with $i$, so this difference must be zero everywhere.
Independence of the diagonal differences then gives no extra identity.
For $n=2$, the three attainable vectors $(2,1,1,0)$, $(0,2,2,0)$ and
$(0,1,1,2)$ already span the required affine plane.

If one forgets orientation and retains multiplicities, each loopless
degree is $m+D_x$. Thus the same balance equations survive. More generally
an edge weighting $c_{ij}=c_{ji}$ gives a constant weighted sum across
all loopless layers exactly when there exist a constant $b$ and potentials
$p_i(u)$ such that for every $i\ne j$,

$$
 c_{ij}=b+p_{i+1}(\lfloor j/2\rfloor)-p_i(j\bmod h).
$$

Sufficiency is telescoping. Necessity follows from (1) and the diagonal
identities since a constant per arrow represents normalization.
Collapsing repeated undirected edges into a simple graph is nonlinear,
and these conclusions do not automatically pass to that operation.

## An obstruction to nonnegative realization

For every $n\ge3$ take a cyclic string of **twice** the usual length with
ones at positions $2,4,\ldots,N$ and zeros elsewhere. For each row $i$
take the windows at positions $i$ and $i+N$. This gives a nonnegative
integral matrix obeying (1), with row sum two and zero diagonal.

Indeed the first lap avoids a loop by the low bit for $i\ge1$, and its
window at zero includes bit 2. On the second lap row zero has low bit one.
At other rows $i>0$ the second window is either zero or divisible by
$2^{N-i}$ through wraparound. In the latter case $N-i<n$ and
$2^{N-i}$ divides $N$ but cannot divide $N-i$, so it cannot divide $i$.

At each row the two starting states differ already among their first two
bits. At zero their low bits differ, at even positive positions their low
bits differ, and at odd positions their next bits differ. In the graph
whose states include position modulo $N$, the selected transitions
therefore form one cycle of length $2N$. No walk closes in $N$ steps.
There is no legal single-layer word even supported by these entries.
This rules out a nonnegative decomposition despite all the affine laws.

# 4  Uniqueness of the affine cut

Let $n\ge3$. Suppose the two color classes of a complete bipartite graph
are given by a nonconstant affine binary function of the label bits.
Color inversion is irrelevant, so drop the constant and write
$c(x)=\sum_{j=0}^{n-1} f_j x_j$ over $\mathbb F_2$. Write
$F(z)=\sum_j f_j z^j$.

**Theorem.** A loopless undirected overlay realizes this cut if and only if

$$
F(z)=(1+z)^{n-1}\pmod 2.
$$

This one cut actually supports **both** orientations of every crossing edge.
The one-orientation allowance creates no additional affine solutions for
$n\ge3$. It does produce another solution at $n=2$. No linearity assumption
is made on individual words.

## Proof

Let $T$ shift a binary sequence one place, $(Tw)_i=w_{i+1}$. A whole word
stays across the cut exactly when

$$
F(T)w=b,\qquad b_i=1+c(i).
$$

Write $t$ for the multiplicity of the root 1 of $F$. The operator $T$
on cyclic words is a cyclic permutation with a cyclic basis, so its
module is $\mathbb F_2[z]/((z+1)^N)$ since $z^N-1=(z+1)^N$.
Equivalently, the vectors $e_r(i)=\binom{i}{r}\bmod 2$ for
$0\le r<N$ form a triangular basis, and $(1+T)e_r=e_{r-1}$
with $e_{-1}=0$. Pascal's identity also holds across the wrap since
$\binom{N}{r}$ is even for $0<r<N$. Therefore $F(T)$ has kernel
dimension $t$ and image spanned by $e_0,\ldots,e_{N-t-1}$.
Indeed its factor coprime to $z+1$ acts invertibly and commutes with $T$.

The $j$th bit of $i$ is $e_{2^j}(i)$, by expanding
$(1+z)^i=\prod_{j:i_j=1}(1+z^{2^j})$ in characteristic two.
Thus $b$ belongs to the image since $N/2\le N-t-1$.
There are exactly $2^t$ legal words. A solution can be constructed
in this basis by inverting the coprime factor and lifting $e_r$ to
$e_{r+t}$, then adding arbitrary kernel elements.

A balanced cut has $N^2/4$ edges. Each word supplies at most $N$, so
$t\ge n-2$. If $t=n-1$ the stated polynomial is forced. All $N/2$
words then give distinct proposals at every row, since the nonzero
end coefficients make either direction deterministic from the
overlap. They cover every opposite-color target.

It remains to exclude $t=n-2$. The only possibilities are
$(1+z)^{n-2}$ and $z(1+z)^{n-2}$. Equality in the edge count would
require **every** legal word, with exactly one arrow across the entire
group for each crossing pair.

In the first case $c$ ignores the high bit. Define
$f(y)=c(\lfloor y/2\rfloor)$ and $g(x)=c(x+1)$. In the second case
$c$ ignores the low bit. Use $f(y)=c(2y\bmod N)$ and $g(x)=c(x-1)$.
Positions wrap. In each case a proposed arrow $x\to y$ across the cut
requires $f(y)+g(x)=1$, by the next or previous window respectively.
Exactly $N/4$ possible labels in a row meet this additional condition.
The linear forms $c$ and $f$ are distinct and nonzero, hence independent.
Counting the arrows row by row now makes this condition sufficient too.

Exactly one orientation per crossing pair implies
$(f+g)(x)+(f+g)(y)=1$ on every such pair. The complete bipartite graph
is connected, so $f+g=c+\text{constant}$. In the first case only $f$
depends on the highest bit, a contradiction. In the second case compare
$x=2u$ and $x=2u+1$. The value of $c$ stays fixed while $f$ flips.
Thus $c(2u-1)$ and $c(2u)$ must differ for every $u$. Since $c$
ignores the low bit, this forces alternation on successive pairs,
so $c$ depends only on bit 1. Its high coefficient is nonzero and
$n\ge3$, a contradiction. This proves the theorem.

For the resulting Pascal cut, put $d=n-1$. Its legal words have the
particularly simple description

$$
w= e_d+\sum_{j:f_j=1}e_{2^j+d}
 +\sum_{r=0}^{d-1} a_r e_r,\qquad a_r\in\mathbb F_2.
$$

Only $N/2$ explicitly generated integers are relevant, even though the
unrestricted word space has size $2^N$. To minimize an undirected cover
of this cut one can feed those integers to the seed graph in the next
section. The graph itself has parameters $(N,N/2,0,N/2)$.

# 5  Complete bipartite targets and a graph on seeds

For an order $n$ cyclic binary word of length $N=2^n$, write $M=N/2$.
The window at position $i$ has value $W_i$, with bit $i$ contributing its
least significant bit and indices taken modulo $N$. The layer contains
the arrows $i\to W_i$. The target is a balanced complete bipartite graph
on these fixed numeric labels. A coloring $c$ specifies its two sides.
All words in a cover must stay across the cut, so
$c(W_i)=1\oplus c(i)$. An undirected cover needs at least one orientation
of every crossing pair. A bidirectional cover needs both. The group is
a set of whole words, and shared edges are allowed unless specified.

## An exact reduction for all endpoint-bipermutive colorings

Suppose flipping either the low or the high bit of a label flips its
color. Equivalently, for a Boolean function $g$ on the $n-2$ middle bits,

$$
c(x)=x_0\oplus x_{n-1}\oplus g((x\mathbin{\gg}1)\bmod (N/4)).
$$

This restriction is essential to the reduction. First simulate one lap
from **every** initial state $s\in[0,M)$, even those that fail to close.
Set $v_0=s$ and compute

$$
j_i=v_i+M(1\oplus c(i)\oplus c(v_i)),\qquad
v_{i+1}=\lfloor j_i/2\rfloor.
$$

Flipping the high bit flips the color, so $j_i$ is the only permitted
window with those low $n-1$ bits. The two states $2t,2t+1$ differ in their
low bit, so the two next states are $t,t+M/2$ in some order. Thus every
step permutes the state set. At each position the proposed windows
run over every opposite-color label exactly once.

Let $B$ be the seeds with $v_N\ne s$. A closing seed produces a legal
cyclic word with bit $i$ equal to $v_i\bmod 2$. Overlap and closure
ensure that rereading all its windows reproduces the proposals. Conversely,
every legal word has exactly one such seed.

Construct a graph $H$ on the $M$ seeds. For each crossing pair $\{i,j\}$,
join the seed proposing $i\to j$ to the one proposing $j\to i$.
Keep self-loops. Parallel edges can be merged.

**Theorem.** A seed set $S$ gives an undirected cover exactly when it
avoids $B$ and is a vertex cover of $H$, including every looped vertex.

**Proof.** Each crossing pair has exactly the two proposed orientations
and each has a unique owner. At least one of these owners has to be
selected. A nonclosing seed cannot supply an actual word. These are all
the constraints.

Several consequences follow immediately.

* Bidirectional coverage is possible exactly when $B$ is empty, and then
  all $M$ words are required for bidirectional coverage.
* Undirected coverage is possible exactly when $B$ is independent,
  with a loop counting as an internal edge.
* When feasible, let $U$ omit $B$, all its neighbors, and all looped
  seeds. The minimum undirected group size is
  $M-|B|-\alpha(H[U])$, where $\alpha$ is the independence number.
  Its multiplicity is the number of maximum independent sets of $H[U]$.
  Indeed, the omitted seeds are exactly $B$ together with any independent
  subset of $U$. This also counts the groups at *every* size.
* If distinct layers must be edge-disjoint, every nonloop edge of $H$
  requires exactly one selected endpoint. This is a two-coloring test
  on the loop-deleted graph, with looped vertices forced in and $B$
  forced out. A loop represents two arrows of a single layer.

Building $H$ takes $O(N^2)$ elementary steps, followed by a separate
optimization on at most $M$ vertices. Finding a maximum independent set
may still take exponential time.

## Why this class contains all bidirectional solutions

For any $t<M$, the current window lies in $\{2t,2t+1\}$ exactly when the
next lies in $\{t,t+M\}$. Write $L,R$ for the sets of colors of those
two pairs in order. With every outgoing crossing arrow realized,

$$
[1-c(i)\in L]=[1-c(i+1)\in R]
$$

for every $i$. A nonconstant cyclic color string has transitions 01
and 10. Unless it alternates perfectly, it has at least one more
transition type. This forces the four membership indicators for
$0,1$ in $L,R$ to agree, so both sets contain both colors. Perfect
alternation fails too, because the first pair has both colors and
the second pair has just one. This proves the claimed restriction
for $n\ge2$.

## Finite checks

Compile and run the standalone C17 verifier.

```sh
cc -std=c17 -O3 -march=native cuts.c -o cuts
./cuts --full
```

The first census visits every balanced coloring with the top vertex in
side zero to quotient out exchanging sides. Each row starts with every
opposite-color label allowed. One ascending pass removes labels that
have no compatible previous window. One descending pass does the same
for the next window. Empty rows and edges missing both orientations
reject a cut immediately. These deletions preserve every cyclic solution.

For the surviving cuts, a forward pass from each seed records reachable
windows. A backward pass from the same seed keeps just the windows on
closed walks. The union over seeds therefore gives an exact directed
support, even for colorings outside the theorem. The final test checks
both directed and undirected coverage.

| N | Cuts | Filtered | Bipermutive | Undirected | Both |
|---:|---:|---:|---:|---:|---:|
| 4 | 3 | 2 | 1 | 2 | 1 |
| 8 | 35 | 2 | 2 | 1 | 1 |
| 16 | 6,435 | 8 | 8 | 1 | 1 |
| 32 | 300,540,195 | 128 | 128 | 1 | 1 |

At $N=4$ the word `0x6` gives the undirected-only cut with sides
$\{0,1\}$ and $\{2,3\}$. At $N=32$ the sole successful cut has
color mask `0x5555aaaa`, with bit $i$ giving $c(i)$.

The second check builds the seed graph for feasible normalized tables.
Bit $t$ of the displayed table is $g(t)$, with $g(0)=0$ to fix side
exchange. For $N\le64$ every such table is tested, including those
with nonclosing seeds. At $N=128$ the verifier tests just the one table
shown. The group counts are for minimum undirected covers.

| N | Table | Nonclosing | Minimum words | Groups |
|---:|---:|---:|---:|---:|
| 4 | `0x0` | 0 | 2 | 1 |
| 8 | `0x0` | 0 | 3 | 1 |
| 16 | `0x6` | 0 | 6 | 1 |
| 32 | `0x0` | 0 | 14 | 2 |
| 64 | `0x54aa` | 0 | 30 | 3 |
| 64 | `0x552a` | 0 | 30 | 2 |
| 64 | `0x55aa` | 0 | 30 | 2 |
| 128 | `0x33cc33cc` | 0 | 60 | 1 |

The two nonlinear tables at 64 are interchanged, up to color inversion,
by the label map $x\mapsto63-x$. Yet the two minimum group counts differ.
Consequently this relabeling of the target does not preserve the family
of machine covers. Section 10 gives a larger cut for which even
the two notions of coverage differ.

## Complete classification through 64 vertices, including unequal sides

**Finite theorem.** For $N=8,16,32,64$, every complete bipartite graph
realizable as a union of whole loopless layers on the fixed labels, with
both sides nonempty, has equal sides and supports **both** orientations
of every crossing edge. The numbers of distinct cuts are $1,1,1,3$,
respectively. This holds even though only one orientation per edge
is required and no a priori algebraic condition is placed on the colors.

The extra step is an exhaustive search over partial colorings. Fix
$c(0)=0$ to quotient out exchanging sides. Let $Z,O$ be the sets of
vertices already assigned colors zero and one. For each phase $i$, keep
a set $A_i$ of possible targets and a set $R_i$ of required neighbors.
Start with

$$
(A_i,R_i)=
\begin{cases}
(V\setminus Z,O)&i\in Z,\\
(V\setminus O,Z)&i\in O,\\
(V\setminus\{i\},\varnothing)&i\notin Z\cup O,
\end{cases}
$$

where $V=\{0,\ldots,N-1\}$. This includes every possible legal arrow
in any completion, and only pairs that must cross belong to $R_i$.

On an ascending pass intersect $A_i$ with the possible successors of
$A_{i-1}$, then on a descending pass with the possible predecessors of
$A_{i+1}$. All subscripts wrap. The successor set of $x$ is
$\{\lfloor x/2\rfloor,\lfloor x/2\rfloor+N/2\}$, and the predecessor
set is $\{2x,2x+1\}$ reduced modulo $N$. After each intersection reject
a node if its updated row is empty or some $j\in R_i$ satisfies both
$j\notin A_i$ and $i\notin A_j$. Inductively these intersections
preserve every word legal for any completion. A nonempty cut needs at
least one such word and has to cover every already required pair. Thus
each rejection certifies the entire subtree.

At each surviving node try both colors for the next vertex, taking
quartets $2t,2t+1,2t+N/2,2t+N/2+1$ in increasing $t$. This order exposes
the two kinds of overlap constraints early. At a complete assignment
test whether each pair differing only in its lowest or highest bit
contains both colors. No test of balance is used.

| $N$ | Nodes visited | Surviving leaves | Both ends flip | Exceptional mask |
|---:|---:|---:|---:|---:|
| 4 | 13 | 2 | 1 | `0xc` |
| 8 | 75 | 3 | 2 | `0x7e` |
| 16 | 751 | 9 | 8 | `0x7ffe` |
| 32 | 21,781 | 129 | 128 | `0x7ffffffe` |
| 64 | 12,517,779 | 32,769 | 32,768 | `0x7ffffffffffffffe` |

The mask has bit $i$ equal to $c(i)$. For every listed $N\ge8$ the
sole exception to endpoint bipermutivity has $Z=\{0,N-1\}$. It admits
no legal word. At all consecutive positions $1,\ldots,N-2$ the window
would be either all zeros or all ones. The windows overlap, so they
would all agree. They cover the entire word since $n\ge3$, forcing a
constant word and a loop. The remaining candidates are exactly the
normalized endpoint-bipermutive tables. Applying the seed graph test
to those tables gives the stated counts and checks that every feasible
case has all seeds closing. At $N=4$ the exceptional mask is feasible,
so the bound on $N$ matters.

To reproduce the partial-coloring census, compile and run
`localcuts.c`. The output is recorded in `tests/localcuts.expected`.
The seed test is independent of this enumeration. Together they
establish the finite theorem. The unrestricted classification for
$N\ge128$ remains open here.

# 6  A restriction on XOR-invariant numberings

Assume the **final labeled graph** is XOR-invariant. Vertices $x,y$
are adjacent exactly when $x\oplus y$ belongs to a fixed set $S$ of
nonzero $n$-bit integers. Individual layers need no symmetry. Write

$$
W=\{s\bmod M:s\in S\},\qquad H=\{\lfloor s/2\rfloor:s\in S\},
\qquad G(x)=(x\oplus\lfloor x/2\rfloor)\bmod M.
$$

Here $M=N/2$ and both complements below are relative to $0,\ldots,M-1$.
The kernel of the binary linear map $G$ is $\{0,N-1\}$. In particular
$G$ is a bijection on even inputs and also on odd inputs. Let $F(z)$
denote the even preimage of $z$.

**Theorem.** In any realizable graph of this form, $F(W^c)$ is
independent, and if nonempty it can be extended by at least one odd
vertex. $F(H^c)$ is also independent. Consequently the independence
number satisfies

$$
\alpha\ge\max\big( |W^c| + 1, |H^c| \big).
$$

## Proof for even differences

For $x\to y$ to be a legal arrow its successor must be possible.
Projecting the next XOR difference onto its low $n-1$ bits requires

$$
((x+1)\oplus\lfloor y/2\rfloor)\bmod M\in W.
$$

All positions wrap modulo $N$. For even $x$ and even $y=x\oplus s$,
the left side is $G(x)\oplus 1\oplus\lfloor s/2\rfloor$. The reversed
test differs by $G(s)$. As $x$ ranges over the even positions the first
test takes every value exactly once. Thus if $s\in S$ is even, no two
members of $W^c$ can differ by $G(s)$, since this would block both
orientations of a required edge. By linearity $F(W^c)$ is independent.

For the predecessor the corresponding test is

$$
(\lfloor (x-1)/2\rfloor\oplus y)\bmod M\in H.
$$

For odd $x$ and even $s$ this is $G(x)\oplus (s\bmod M)$, the reverse
differs by $G(s)$, and the same argument gives the claim for $H^c$.

## The extra odd vertex

Write $B=W^c$. If $B$ is empty, the bound $\alpha\ge1$ is automatic.
Otherwise compare the low bits of its elements against the alternating
pattern with bit $j$ equal to $j\bmod2$. Choose the smallest $j$ in
$0,\ldots,n-3$ such that some $z\in B$ deviates at bit $j$. If none
deviates set $j=n-2$ and choose any $z\in B$. Put $r=j+1$ and
$D=(2^{r+1}-2)\bmod M$. Let $v$ be the odd preimage of $z\oplus D$.

For any $z'\in B$, put $s=v\oplus F(z')$. This $s$ is odd and

$$
G(s)=z\oplus z'\oplus D.
$$

Because $z$ and $z'$ agree in positions below $j$, we get $s_0=1$
and $s_i=i\bmod 2$ for $1\le i\le j$. Indeed, bit 0 of $D$ is zero
and bits 1 through $j-1$ are one. Choose the unique even $x$ for which,
writing $y=x\oplus s$,

$$
((x+1)\oplus\lfloor y/2\rfloor)\bmod M=z.
$$

This rules out $x\to y$. To check the opposite direction, observe that
$G(y)=z\oplus(s\bmod M)\oplus1$. Its bits below $j$ are all zero.
Since $y$ is odd, its low $r$ bits are all one. If $j<n-2$ then bit $j$
of $G(y)$ is one by the chosen deviation (for $j=0$ the two extra ones
cancel), so bit $r$ of $y$ is zero. In either case

$$
(y\oplus(y+1))\bmod M=(2^{r+1}-1)\bmod M.
$$

For $j=n-2$, only the low $n-1$ bits matter. The reversed successor
test now equals $z\oplus G(s)\oplus D=z'$. Both directions fail.
Hence $s\notin S$, proving that $v$ can be added to the entire
independent set.

## Strongly regular consequence

For a $k$-regular XOR graph with common-neighbor counts $\lambda,\mu$,
let $\nu(a)$ be $\lambda$ if $a\in S$ and $\mu$ otherwise, for $a\ne0$.
Projection modulo $M$ identifies pairs differing by $M$, so

$$
|W^c|=M-k+\nu(M)/2,\qquad |H^c|=M-k+\nu(1)/2.
$$

Indeed $|S\cap(S\oplus a)|$ counts the common neighbors of zero and
$a$, and each double-occupied fiber contributes twice. If the least
adjacency eigenvalue is $-t$, then $\alpha\le Nt/(k+t)$. To see this,
subtract the mean from the indicator of an independent set of size $a$
and apply the least-eigenvalue bound on its quadratic form.
This gives $-ka^2/N\ge -t(a-a^2/N)$.

For example, consider the two parameter families

$$
N=q^2,\qquad k=(N\pm q)/2,\qquad \lambda=\mu=(N\pm2q)/4
$$

with the same sign throughout. Since $A^2=(k-\mu)I+\mu J$, where $J$
is all ones, $t=q/2$. The two bounds require

$$
N/8\mp q/4 + 1\le\alpha\le N/(q\pm 1 + 1).
$$

For $q=8$ the plus case requires $\alpha\ge7$ and $\alpha\le6.4$,
and the minus case requires $\alpha\ge11$ and $\alpha\le8$.
For powers of two $q\ge16$, the lower bound in both cases exceeds $q$,
while the upper bound is at most $q$. Thus neither family admits an
XOR-invariant overlay in any such order $q\ge8$. This theorem concerns
XOR-invariance in the actual position labels. It does not exclude other
numberings of the same abstract graphs.

## A positive example on 256 vertices

Let $U,V$ be the binary spans of the following decimal integers.

$$
U=\operatorname{span}(127,121,253,158),\qquad
V=\operatorname{span}(190,222,186,75).
$$

They are four-dimensional with trivial intersection. Take $S$ to be the
complement of $U\cup V$ in the 256 labels. Under the unique decomposition
$x=u\oplus v$, adjacency means that **both** coordinates differ. This is
the complement of the 16 by 16 rook graph. It has degree $15^2=225$, with
$14^2=196$ common neighbors for adjacent pairs and $14\cdot15=210$ for
nonadjacent pairs. Both graph and complement are connected.

The accompanying Python check tests every edge by exact cyclic state
propagation. It finds 56,460 possible directed arrows, collectively
covering all 28,800 undirected edges. A separate computation with
`realize` produced and rechecked a 187-word cover. Since each layer
adds at most 256 edges the minimum lies in $[113,187]$.
To regenerate this witness, run from the source directory

```sh
python3 xor.py --rows | ./realize -W > rook256.words
./realize -n 8 < rook256.words
```

With the usual high-nibble and low-nibble coordinates, the same
abstract graph supports only 32,711 directed arrows and 23,150 of the
required 28,800 undirected edges. This is an exact impossibility
certificate for that numbering.

# 7  A density threshold for fixed vertex labels

Let $N=2^n$, $M=N/2$, and let $n$ tend to infinity. Sample the
simple graph on the **fixed labels** $0,\ldots,N-1$ by deleting each
unordered edge of the complete graph independently with probability $q$.
Loops are always forbidden. A layer is one whole cyclic binary word of
length $N$, with the low bit first in each length-$n$ window. An
overlay takes the simple undirected union of any number of layers. The
layers may share edges.

**Theorem.** With probability tending to one the sampled graph is realizable
if $q=o(N^{-1/2})$. With probability tending to one it is unrealizable
if $q\sqrt N\to\infty$ and $(1-q)N^2\to\infty$.
In particular, $N^{-1/2}$ is the threshold scale for the missing-edge
probability near the complete graph. Section 7.6 gives the exact limit in the critical
window $q\asymp N^{-1/2}$.

For any fixed $0<q<1$, the probability of realizability even after an
arbitrary relabeling is $\exp(-\Omega(N^2))$.

A word is legal when all its arrows are allowed. A required unordered edge
is covered if a legal word has an arrow in either orientation. We may choose
a different word for every edge since combining legal words introduces no
forbidden edges.

## 7.1  Extension trees

All position arithmetic is modulo $N$. For a proposed orientation
$a\to b$, fix the $n$ word bits at positions $a,\ldots,a+n-1$
to encode $b$. Call this the anchor. Grow two binary trees by appending
one bit to the right at each step or prepending one bit on the left at each
step. At depth $1\le k<n$, the proposed labels at the new positions
are

$$
\begin{array}{c|c|c}
&\text{position}&\text{possible labels, }0\le r<2^k\\ \hline
+&a+k&\lfloor b/2^k\rfloor + rN/2^k\\
-&a-k&(2^k b+r)\bmod N .
\end{array}
$$

The parameter $r$ enumerates all choices of the new bits. Each label at
depth $k$ occurs exactly once. A forbidden node at depth $k$ removes
a fraction $2^{-k}$ of full-length extensions, counting the descendants
of that node. Losses can overlap. Use the same trees for $b\to a$, giving
four trees for the unordered pair.

Fix $h=9$ throughout. The following claims concern sufficiently large
$n$, in particular $n>h$. Constants depending on $h$ are absolute.

### Loops alone always leave a positive fraction

At each depth there is at most one loop node. If the first four levels
have a missing loop or one of those loop nodes descends from an earlier
loop node, the total removed fraction at all depths through $h$ is at
most $\sum_{k\ge 1}2^{-k}-2^{-4}=15/16$.

For the forward tree, assume there are loops at depths one through four.
Write $u=\lfloor b/2\rfloor$. The first loop forces $u\equiv a+1\pmod M$.
The others require
$$
\lfloor u/2^{k-1}\rfloor\equiv u+k-1\pmod{N/2^k}.
$$
At $k=2$, multiplying by two modulo $M$ gives
$u\equiv-2-(u\bmod2)\pmod M$.
The value $M-2$ fails the equation for $k=3$, and $M-3$ fails
the one for $k=4$.

For a backward loop at depth $k$,
$$
a\equiv 2^k b+k+r_k\pmod N,\quad 0\le r_k<2^k.
$$
If there are loops at depths one and two, then
$2b\equiv -1+r_1-r_2\pmod N$, so $b\equiv-x\pmod M$ with
$x\in\{0,1,2\}$. The third loop requires
$r_3\equiv 6x+r_1-2\pmod N$, possible only for $x=1$.
Hence $a\equiv -1+r_1\pmod N$ is $N-1$ or zero. In either
case the second loop descends from the first. Indeed its two prepended
bits encode $(a-2)\bmod4$, whose higher bit equals $(a-1)\bmod2$,
the first loop's bit. Thus **each tree retains at least a fraction
$1/16$ through depth $h$ with loops alone**.

## 7.2  Simultaneous shallow survival

Call a tree bad when it retains less than $1/16$ through depth $h$
after accounting for loops and random deletions. We show that with high
probability every present edge has an orientation with neither tree bad.
A fixed pair uses only $O_h(1)$ unordered edges in these shallow trees.

**Generic pairs.** Except for $O_h(N)$ pairs, the positions for the
four trees, one per tree and depth, are all distinct, and none of their
proposed labels equals any such position or either anchor position.
Indeed a coincidence of positions requires $a-b$ to be one of
$O_h(1)$ offsets. To see the label bound, a proposed position has the
form $t=a+d$ or $t=b+d$ for a fixed $|d|\le h$. A forward
label hitting it implies $b\equiv 2^kt+r\pmod N$ for some
$0\le r<2^k$. A backward hit implies
$t\equiv 2^k b+r\pmod N$. Either relation fixes one variable
given the other, or fixes one by an odd coefficient $2^k-1$.
Interchanging $a,b$ gives all cases.

In a generic pair there are no loops and no repetitions of the unordered
edges in the four trees. Any one deletion removes at most half the leaves
of one tree. Losing both orientations therefore needs at least four
distinct deletions. A union bound over the generic pairs costs
$O_h(N^2 q^4)$.

**Exceptional pairs.** In any one tree an unordered nonloop edge occurs
at most twice, once from each endpoint, since a depth uses a different
position and each label occurs at most once at that depth. A single
deletion therefore removes at most $1/2+1/4$ of its leaves. If either
orientation has no loops in either of its trees, losing it requires at
least two deletions.

It remains to examine pairs with loops in both orientations. Shallow loops
are described by the congruences
$$
\begin{aligned}
b&\equiv 2^k a + 2^k k+r \pmod N &&\text{(forward from }a\text{)},\\
b&\equiv 2^k a + k+r' \pmod N &&\text{(backward from }b\text{)},
\end{aligned}
$$
and their versions interchanging $a,b$. Here $0\le r,r'<2^k$.
The simultaneous solutions of two such relations with different slopes
number $O_h(1)$. Elimination gives a congruence with a fixed nonzero
integer coefficient $2^k-2^l$ or $2^{k+l}-1$, and the number
of solutions modulo $N$ is at most the absolute coefficient. There
are only constantly many relations.

Outside these $O_h(1)$ pairs, two loops in opposite orientations
must have the same slope and intercept. Their intercepts coincide only
if $(2^k-1)k=r'-r$, which forces $k=1,r=0,r'=1$. Up to
swapping the endpoints this is $b\equiv 2a+2\pmod N$. There is
precisely one loop in each affected tree, at depth one. A single deletion
that misses the surviving depth-one edge loses at most an additional
$1/4+1/8$ in that tree, too little to make it bad. The two surviving
depth-one edges are
$$
\{a+1,(a+1+M)\bmod N\},\qquad \{b-1,b-2\}
$$
with all endpoints read modulo $N$. Their cyclic separations are
$M$ and one, respectively. They are distinct, so at least two
deletions are needed to lose both orientations here as well.

For the remaining $O_h(1)$ pairs there are no random deletions in the
shallow trees with probability $1-O_h(q)$, and the loops-alone bound
applies. The total failure probability so far is at most
$$
O_h(N^2q^4+Nq^2+q)=o(1).
$$

## 7.3  Extending to depth $n-1$

Put $B=\lfloor N^{1/20}\rfloor$. For each source row, direction,
and depth $h<k<n$, the depth-$k$ candidate sets, as the anchor label
varies, partition the label space after identical sets are identified.
They are residue classes modulo $N/2^k$ in the forward case and aligned
intervals of size $2^k$ in the backward case. Divide each set into
$\lceil 2^k/B\rceil$ blocks of size at most $B$.
There are at most $2N^2n$ blocks in all. Within one row different
nonloop labels have independent edge deletions. The probability of five
or more random deletions in any block is at most
$$
2N^2 n\binom{B}{5}q^5 = o(1).
$$
Each block thus has at most five forbidden positions including a possible
loop. The additional fraction removed from any tree is bounded by
$$
\sum_{k=h+1}^{n-1}5\lceil 2^k/B\rceil 2^{-k}
\le 5\cdot 2^{-h}+5n/B.
$$
Consequently both trees in the chosen orientation have more than a
$1/20$ fraction of valid leaves for sufficiently large $N$,
since $1/16-5/512>1/20$. Each side has more than $N/40$
valid extensions. The same block bound at depth $n-1$ shows that the
maximum number $D$ of forbidden labels in a row, including its loop,
is at most $10\lceil M/B\rceil=O(N/B)$.

## 7.4  Joining the two sides

Fix an allowed orientation with at least $L$ good depth-$n-1$
extensions on either side. Sample each side uniformly from its good
extensions, independently. Leave the anchor fixed and choose the other
unused bits independently and uniformly. The two extension blocks are
disjoint since $N$ is sufficiently large. Position the anchor at
offset zero. The only remaining windows to check start at offsets
$n,\ldots,N-n$. Each of them overlaps at most one conditioned block
for $N\ge 4n$. Its probability of using a forbidden label is at most
$$
p=\frac{D}{N}\frac{2^{n-1}}{L}=\frac{D}{2L},
$$
since conditioning on a good extension magnifies any probability by at
most $2^{n-1}/L$.

View each whole extension block as one independent random variable.
All remaining windows touching the block immediately after the anchor
contain its last bit. All those touching the block immediately before
the anchor contain its first bit. Hence any two events that use the
same block also have overlapping windows. Each bad event depends on a
set of variables shared with at most $d=2n-2$ other events.

For completeness, the symmetric local lemma here follows by setting
$x=1/(d+1)$. If $ep(d+1)\le1$, then
$p\le x(1-x)^d$. Induction on the number of events conditioned
absent bounds the conditional probability of any further bad event by
$x$. First condition on the nonneighbors, which involve disjoint
variables from the event in question. Then conditioning on absence of
its at most $d$ neighbors divides by a probability at least
$(1-x)^d$ by the induction hypothesis and the product rule. The
product rule now gives positive probability that no bad event occurs.

Here $L>N/40$ and $D=O(N/B)$, so $ep(d+1)=O(n/B)=o(1)$.
Every edge has a legal witness, proving the upper assertion.

## 7.5  The converse

For a generic pair $\{a,b\}$, require the edge itself to be present
and delete both possible forward successors of each orientation. This
uses five distinct edge variables and ensures that no word can cover
that pair. Its probability is $(1-q)q^4$.

Each edge variable is used by at most five of these tests. It can be
the central edge of its own test. If it is a forward successor from
position $u$ to label $v$, the anchor position is $u-1$
and the anchor label has only two possibilities,
$2(v\bmod M)$ and $2(v\bmod M)+1$. Interchanging $u,v$
accounts for at most two more central pairs. Greedily choosing tests
with disjoint variables therefore gives $\Omega(N^2)$ independent
tests. The probability of no obstruction is bounded by
$$
\exp[-\Omega(N^2(1-q)q^4)].
$$
This tends to zero under the stated assumptions, splitting at $q=1/2$ to see that the exponent
diverges in both ranges. At fixed density, even
multiplication by $N!$ for all possible relabelings leaves the bound
$\exp(-\Omega(N^2))$. The argument needs no monotonicity of the
class of realizable graphs.

## 7.6  The exact limiting law

Suppose $q\sqrt N\to c$ for any $0\le c<\infty$. Then
$$
\boxed{\Pr(G\text{ is realizable})\ \longrightarrow\
       \exp(-c^2/2-2c^4).}
$$
With probability tending to one, an edge can be covered if and only if
at least one of its orientations has both an allowed immediate predecessor
and an allowed immediate successor. This equivalence holds simultaneously
for all present edges.

In fact Sections 7.3 and 7.4 work unchanged for $q=O(N^{-1/2})$.
It remains to identify exactly when both orientations lose at least one
shallow tree. Here and below a deletion refers to a distinct unordered
nonloop edge.

### Generic pairs

Refine the generic set of Section 7.2 by excluding any pair for which
a depth-one label from one orientation equals a depth-one label from the
other orientation, in any two directions. This adds only $O(N)$
exceptional pairs. For each fixed $a$, there are at most four such
labels generated by $a$, and each has at most two preimages $b$
in either direction.

With probability tending to one no generic pair incurs five or more
shallow deletions, by the bound $O_h(N^2q^5)=o(1)$. A lost orientation
requires two deletions. If both orientations are lost, each lost tree
therefore uses exactly two deletions. Unless both are at depth one, the
loss is at most $1/2+1/4$, insufficient to make a tree bad. Hence the
obstructions are exactly the following patterns of four missing edges.

Choose the unordered anchor pair, then choose independently for each
orientation which direction to block. Delete the two depth-one edges
in that direction for each orientation. The deleted edges form two
vertex-disjoint stars with two leaves each. The two centers can be
read back from this graph by degree. Leaf separation $M$ identifies
a forward star, and separation one identifies a backward star. Subtract
one from a forward center and add one to a backward center to recover
the two anchor positions. Thus no patterns coincide, giving
$4\big(\binom N2-O_h(N)\big)=2N^2+O_h(N)$ distinct patterns.

### Exceptional pairs

We may discard the following $O_h(1)$ pairs from the analysis.

1. Pairs satisfying two shallow loop equations of different slopes.
   Section 7.2 gives the bound.
2. Pairs for which a nonloop variable repeats within a single tree.
   That would require the same edge traversed in reverse at distinct
   depths $k,\ell$. In a forward tree this gives
   $b\equiv 2^k(a+\ell)+r\equiv 2^\ell(a+k)+r'\pmod N$.
   In a backward tree it gives $a-\ell\equiv 2^k b+r$ and
   $a-k\equiv 2^\ell b+r'\pmod N$. As in Section 7.2, the slopes differ,
   and all coefficients and offsets are bounded in terms of $h$.
3. Pairs having both a loop somewhere and a nonloop variable shared
   across the two orientations. Such sharing requires either coincident
   source positions, $a\pm k=b\pm\ell$, or a proposed label in the
   tree from $a$ equal to $b\pm\ell$. The first equation has slope
   one, different from any loop equation. The second fixes $b$ up
   to $O_h(1)$ choices by a congruence with odd coefficient
   $2^k-1$. Together with any loop equation it also bounds the number
   of choices of $a$ by $O_h(1)$.

With probability tending to one these discarded pairs incur no shallow
deletions, by $O_h(q)=o(1)$, and loops alone cannot make any tree bad.
The remaining exceptional pairs have at most two shallow deletions
simultaneously with probability tending to one, by $O_h(Nq^3)=o(1)$.

If no loop occurs, each lost orientation would require both depth-one
edges of one tree deleted. Since only two deletions are available, the
two stars would have to be identical. Their centers and leaf separations
would agree, giving equal directions and then equal anchor positions,
a contradiction.

If a loop occurs, the orientations share no random edge variables.
Each needs at least one deletion to be lost. Hence a double loss
requires a loop in a bad tree in each orientation. By Section 7.2,
up to swapping the anchors this forces $b=2a+2\bmod N$, with a single
loop at depth one in each affected tree. Each remaining deletion has
to strike the surviving depth-one edge in its tree. Put $s=a+1$.
The missing edges are exactly
$$
\{s,s+M\},\qquad \{2s-1,2s-2\}\pmod N.
$$
Conversely, their deletion alone blocks both orientations of
$\{s-1,2s\}$, whenever that edge is present. The same two missing
edges block $\{s+M-1,2s\}$. We take all $s\bmod M$, since for each
index at least one of the two anchor pairs is a nonloop. Choose one such
pair as a designated witness. It is distinct from both deleted edges
for $N>4$, since its two endpoints are $s-1,2s$ for a suitable
representative $s$, and $s-1$ is neither $s$ nor $s+M$ while
$2s$ is neither $2s-1$ nor $2s-2$. These $M$ patterns are
pairwise edge-disjoint, because their antipodal edges are all different
and so are their consecutive edges.

### Counting the obstructions

In both families the probability that any pattern occurs with its
designated anchor edge also missing is $O_h(Nq^3+N^2q^5)=o(1)$.
Together with the classification and the extension argument this shows
that realizability differs from avoidance of all patterns by an event of
probability $o(1)$. It also proves the simultaneous local test stated
above, since the obstructions block both orientations at depth one.

Each edge variable appears in at most 16 four-edge patterns. For an
ordered occurrence $u\to v$, the forward anchor is $u-1$ with
label $2(v\bmod M)$ or $2(v\bmod M)+1$. The backward anchor is
$u+1$ with label $\lfloor v/2\rfloor$ or
$\lfloor v/2\rfloor+M$. There are two orders and two choices of
direction for the other orientation. Discard the $O(N)$ four-edge
patterns meeting a two-edge pattern in an edge variable. This changes
the avoidance probability by at most $O(Nq^4)=o(1)$. The two
families now involve independent sets of variables. Avoiding the
two-edge patterns has probability
$$
(1-q^2)^M\ \longrightarrow\ \exp(-c^2/2).
$$

For the remaining four-edge patterns let $X$ count occurrences.
Their overlap graph joins patterns sharing an edge variable and has
bounded maximum degree. For each fixed $r\ge1$, the contribution
of ordered, pairwise disjoint $r$-tuples to
$\mathbb E[(X)_r]$, with $(X)_r=X(X-1)\cdots(X-r+1)$, tends to
$(2c^4)^r$. Indeed there are $(2N^2+O_h(N))^r$ such tuples up
to a relative error $o(1)$, each with probability $q^{4r}$.

For distinct overlapping patterns in an ordered $r$-tuple, write
$j<r$ for the number of connected components of the induced overlap
graph. There are $O_r(N^{2j})$ choices by choosing one pattern per
component, then extending along spanning trees of bounded degree.
The union contains at least $4j+1$ edge variables since at least
one component contains two distinct patterns. These tuples contribute
at most
$$
O_r\left(\sum_{j=1}^{r-1}N^{2j}q^{4j+1}\right)=o(1).
$$
Thus all fixed factorial moments tend to those of a Poisson variable
of mean $2c^4$. Truncating inclusion-exclusion for $\Pr(X=0)$
at even and odd orders bounds it on opposite sides by partial sums
of $\sum_r(-1)^r\mathbb E[(X)_r]/r!$. Taking $N\to\infty$ and
then the truncation order to infinity gives $\exp(-2c^4)$.
Multiplying the two avoidance limits proves the formula.

### Why the two terms count different things

Let $Z$ count present edges having no legal witness. A stronger conclusion is
$$
Z \xrightarrow{\mathrm d} X_\infty+2Y_\infty,\qquad
X_\infty\sim\operatorname{Poisson}(2c^4),\quad
Y_\infty\sim\operatorname{Poisson}(c^2/2)
$$
with independent limiting variables. To see the factor two, discard the
one exceptional pattern index having a loop among its two anchor pairs.
The probability it occurs is $q^2=o(1)$. With probability tending to
one, both anchors of every remaining occurring two-edge pattern are
present, by $O(Nq^3)=o(1)$. These exceptional pairs are all distinct.
An equality $\{s-1,2s\}=\{t-1,2t\}$ with the endpoints exchanged implies
$3(s+1)\equiv0\pmod N$, forcing $s=t=-1\bmod N$. Meanwhile two
different generic patterns on the same pair would require at least five
deletions, already excluded with high probability. Hence each occurring
two-edge pattern accounts for two uncovered edges and each occurring
four-edge pattern for one.

The two-edge pattern count is binomial with parameters $M,q^2$ and
converges to $Y_\infty$. For the four-edge count the factorial moments
above give convergence to $X_\infty$. For example, independently mark
each pattern with probability $t\in[0,1]$. The same inclusion-exclusion
argument multiplies its term of order $r$ by $t^r$ and gives
$\mathbb E[(1-t)^X]\to\exp(-2c^4t)$, the probability generating
function limit. The two counts after removing overlaps are independent.

# 8  What a change of numbering can buy

Write $\Delta$ for the maximum number of **other** vertices nonadjacent to
one vertex, so $\Delta=N-1-\delta(G)$. Let $d_N$ be the largest integer
such that **every** $N$-vertex graph with $\Delta\le d_N$ has a numbering
realizable as a simple undirected overlay. Layers can overlap.

**Theorem.** For powers of two $N$ tending to infinity there are absolute
positive constants $a,A$ such that

$$
aN^{3/4}\le d_N\le A N^{3/4}(\log N)^{1/4}.
$$

In particular the exponent is $3/4+o(1)$. The proof gives no useful small
value of $N$ at which the lower bound becomes effective. This is a
worst-case guarantee over abstract graphs. It coexists with the much
smaller $\sqrt N$ scale for typical missing degrees in a *fixed* random
numbering, and with failures at missing degree one in a hostile numbering.

## Upper bound

The independent five-edge tests in Section 7.5 of the density proof give,
for a random graph with deletion probability $q$, probability at most
$\exp(-bN^2(1-q)q^4)$ of success for a given permutation, for an absolute
$b>0$. Take $q=C(\log N/N)^{1/4}$ with $C$ sufficiently large. Even
after multiplying by $N!\le N^N$, the bound tends to zero. With probability
tending to one the maximum missing degree is at most $2Nq$. Indeed, if
$X$ counts missing neighbors at a given vertex, then
$\mathbb E[2^X]=(1+q)^{N-1}\le e^{Nq}$, and Markov's inequality followed
by a union bound suffices. Thus graphs of that missing degree exist
with no successful numbering.

## Lower bound, step 1. Which configurations to forbid

Randomly assign the positions $0,\ldots,N-1$ to the vertices of a fixed
graph by a uniform permutation. A **miss** is a pair of different positions
assigned to nonadjacent vertices. Loops are handled separately. We will
forbid certain small sets of simultaneous misses. The sets are forests,
which is important since the missing edges of the given graph can be
highly correlated.

Use the forward and backward extension trees of the density proof, now to
fixed depth $h=10$. For a label $z$, group into one list its offsets
$z+u$ for $-h\le u\le h$ and all distinct formal target expressions

$$
P_{k,r}(z)=\lfloor z/2^k\rfloor+rN/2^k,\qquad
Q_{k,r}(z)=(2^kz+r)\bmod N,
\quad 1\le k\le h,\quad 0\le r<2^k.
$$

Take all offsets modulo $N$. The list has bounded length. Each expression
takes any specified value on at most $2^h$ inputs. Call a label special
if two different expressions in its list agree. Only $O_h(1)$ labels are
special. To check this, write the relation between the input $z$ and the
output $y$ as one of
$y=z+u$, $z=2^k y+s$ with $0\le s<2^k$, or $y=2^k z+r$ modulo $N$.
Two different slopes give a congruence with bounded nonzero coefficient
after eliminating $y$, hence only a bounded number of solutions. Equal
slopes at the same depth in a single list have distinct outputs.

Call a pair $\{i,j\}$ exceptional if its two lists intersect, or both
labels are special. Every label belongs to $O_h(1)$ exceptional pairs.
Moreover any given position appears anywhere in the lists of only
$O_h(1)$ exceptional pairs, by the bounded preimage count. For each
exceptional pair forbid **every individual nonloop miss** in its four
trees. With loops alone, every tree retains at least $1/16$ of its
extensions by Section 7.1 of the density proof.

For any other pair, an edge in the trees of $i\to j$ joins an offset in
the $i$ list to a target in the $j$ list. There are no loops. At least
one list, say the $j$ list, has all entries distinct. Edges in the trees
of $i\to j$ then have private leaves in the $j$ list, different also from
every offset used by the reverse orientation. Edges of $j\to i$ are
distinct even if some of their targets agree, since different levels
use different offsets and targets within a level are distinct. Hence
**any two distinct edges of each orientation together form a four-edge forest**.
Forbid all such sets of four simultaneous misses. This leaves an
orientation with at most one miss in its two trees, so each tree keeps
at least half its leaves. Each position occurs in $O_h(N)$ of these
four-edge patterns as the pair varies.

For the levels $h<k<n$ use the same partition into blocks as in Section 7.3
of the density proof, with $B=\lfloor N^{1/32}\rfloor$. Forbid twelve
nonloop misses in any one block of a row. These are stars on distinct
leaves. There are at most $2N^2 n B^{12}$ such patterns. Each block
then has at most twelve forbidden entries, including its possible loop.
The total further fraction lost on either side is at most
$12\cdot2^{-10}+12n/B$. For sufficiently large $N$ there remains a
fraction at least $1/32$ on each side of the chosen orientation.
Thus $L\ge N/64$ in the joining argument of Section 7.4. With
$D=1+\Delta=O(N^{3/4})$ its local lemma condition holds. It suffices to
avoid the specified miss patterns simultaneously.

## Lower bound, step 2. Finding a permutation

We use the random-injection local lemma of Lu and Székely, specialized
here to permutations. A short proof is included. For a forest of $r$
required misses on $v$ positions, list the events that prescribe a
specific injection of those positions into vertices realizing all those
misses. Each event $E$ has probability $p_E=1/(N)_v$, where $(N)_v$
is the falling factorial. Root each tree and expose children after
parents. The sum of these probabilities for one forest is at most

$$
\frac{N^{v-r}\Delta^r}{(N)_v}=O((\Delta/N)^r).
$$

For events using any specified **image vertex**, the same upper bound
gets an extra factor $O(1/N)$. Choose the position sent to that vertex
in at most $v$ ways and root its component there, saving a factor $N$.
All sizes here are bounded constants.

Join two events when their domain sets or their image sets intersect.
Conditional on avoiding any collection of nonneighbors of $E$, its
probability is at most $p_E$, provided the conditioning has positive
probability. To see this, force the assignments of $E$ in sequence by
swapping the image at each prescribed position with the current holder
of its required image. Each step gives a uniform permutation subject to
the assignments forced so far, by equal preimage counts. An already
true nonneighbor cannot be destroyed by a swap, since neither the
prescribed position nor the required image belongs to it. Thus avoidance
of all the nonneighbors is no more likely after forcing $E$. Bayes'
rule gives the conditional bound.

Put $\Delta\le aN^{3/4}$. The sum of event probabilities touching any
one domain position is bounded by

$$
O_h(\Delta/N)+O_h(N(\Delta/N)^4)
+O(N^2 n B^{12}(\Delta/N)^{12})
\le O_h(a^4)+o(1).
$$

The last term tends to zero even counting *all* the block patterns,
since $2+12/32-12/4<0$. The same bound holds at an image vertex by
the extra $O(1/N)$ factor and the total of $O_h(N)$ exceptional and
$O_h(N^2)$ ordinary patterns. Each injection uses at most 13 positions
and 13 vertices. For sufficiently small fixed $a>0$ and sufficiently
large $N$, each event therefore sees a sum of neighboring probabilities
at most $1/4$. Setting $x_E=2p_E$ gives

$$
p_E\le x_E\prod_{F\sim E}(1-x_F)
$$

since the product is at least one minus the sum of its subtracted
terms. The induction in Section 7.4 works verbatim with these event-specific
$x_E$ and the conditional bound for nonneighbors in place of independence.
All forbidden events can be avoided with positive probability. This
proves the claim, decreasing $a$ if needed for rounding.

## Application to primitive strongly regular graphs

For powers of two $s$ consider the graph on $N=s^2$ cells of an $s$ by
$s$ array with two cells adjacent when they differ in both coordinates.
Its parameters are

$$
\operatorname{SRG}(s^2,(s-1)^2,(s-2)^2,(s-1)(s-2)).
$$

Both it and its complement are connected for $s\ge3$. There are just
$2(s-1)$ missing neighbors per vertex. Thus for **all sufficiently large**
powers of two $s$ a suitable numbering exists. The explicit witness at $s=16$ in the XOR
section is separate from this asymptotic argument.

## An algorithmic consequence

Theorem 6.1 of Harris and Srinivasan applies to the injection events
above with $x_E=2p_E$. Start with a uniform permutation. While a forbidden
forest occurs, take the distinct positions $x_1,\ldots,x_v$ of that
occurrence in a fixed order. For each successive $x_i$, exchange its
image with that at a uniformly chosen position outside
$\{x_1,\ldots,x_{i-1}\}$. The theorem bounds the expected number of
resamplings by

$$
\sum_E \frac{x_E}{1-x_E} =
O_h(\Delta + N^2(\Delta/N)^4 + o(1)).
$$

This is $O_h(N)$ in the range of the theorem and $O_h(\sqrt N)$ for
the rook complements. A full scan can find an occurrence in
$O_h(N^2\log N)$ time by inspecting the shallow pairs and counting misses
in each block, with constant-time adjacency queries. Thus a good numbering
can be found in expected polynomial time for sufficiently large orders.
The constants from these sufficient conditions are large. This theoretical
algorithm is separate from the C programs.

Method reference — L. Lu and L. A. Székely, [Using Lovász Local Lemma
in the Space of Random Injections](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v14i1r63),
Electronic Journal of Combinatorics 14 (2007), R63.

Algorithm reference — D. G. Harris and A. Srinivasan,
[A Constructive Lovász Local Lemma for Permutations](https://theoryofcomputing.org/articles/v013a017/),
Theory of Computing 13 (2017), article 17, Theorem 6.1.

# 9  Single-edge deletions and the affine hull

**Theorem.** For $n\ge3$, deleting *any one* unordered edge from the
complete graph leaves a realizable graph in the given numbering.
Together with the two deletions in the four-class construction this is
sharp for $n\ge4$.

Consequently, **there are no nontrivial affine equations at all on
the simple edge indicators** across arbitrary overlays. Indeed $K_N$
is the union of two different one-edge deletions, and subtracting the
incidence vector of $K_N-e$ from that of $K_N$ gives the coordinate
vector for $e$. Even the integer lattice of differences is full.
In particular, at fixed order the raw directed counts have many linear
laws, yet forgetting multiplicities leaves an affine space of dimension
$\binom N2$. The constraints on simple overlays are genuinely nonlinear.

For $3\le n\le7$ the accompanying test `tests/deletions.py` applies
the exact Boolean return-path test to all deletions. The counts at
$N=8,16,32,64,128$ are respectively 28, 120, 496, 2,016 and 8,128,
all successful. The following uniform argument covers $n\ge8$.
Write $d=n-1$ and $M=2^d$.

## How a partial word can get stuck

Delete the pair $\{u,v\}$, and prescribe one orientation $i\to j$
of a remaining edge. Grow paths forward from the end of that transition
and backward from its start. At phase $t$ the loop label $t$ is
forbidden. Only at $u$ and $v$ is a second label forbidden, namely the
other endpoint of the deleted pair.

Before deletions the transition relation between two successive state
sets is a disjoint union of copies of $K_{2,2}$. In the forward direction, source states
$2a,2a+1$ for $0\le a<M/2$ both go to $a,a+M/2$.
Removing a single transition leaves a
perfect matching, so cannot decrease the size of any reachable set in
either direction.

Two deletions still leave a perfect matching unless they have the
same source or the same destination. A shared source occurs precisely
for $u\oplus v=M$. Only a forward-growing singleton can die in that
case. A shared destination occurs precisely for $u\oplus v=1$. Only a
backward-growing singleton can die then. In the other direction two
reachable states can merge, but each still has an available move.

## A four-step test followed by growth

During the first $d$ steps from a single state, distinct paths in a
fixed direction have distinct endpoints. All newly inserted bits are
still in the state. If $s$ states are reachable, the next count in this
range is at least $2s-1$ at ordinary phases and $2s-2$ at the two
special phases. After these first $d$ steps the count never decreases
at ordinary phases and can lose at most one at each special phase,
since a second deletion removes at most one further destination.

In a direction in which the two forbidden transitions do not share
a source, a singleton always has at least one move. Larger sets
also have a move, so the extension remains nonempty indefinitely.
In the direction where they do share a source, a singleton at a
special phase either dies or branches in two. At an ordinary phase
it stays a singleton only if it was forced by the missing loop.

Four consecutive forced singleton steps are impossible. For adjacent
phases $t,t+1$ the two surviving labels must agree with the forbidden
ones except at the bit newly inserted in the direction of growth.
The overlap then requires

$$
\lfloor t/2\rfloor\equiv t+1\pmod {M/2}.
$$

This necessary condition works in either direction, since only the
middle $d-1$ bits are compared. It gives $t\equiv -2$ or $-3\pmod M$,
impossible at three consecutive positions. Thus in the direction
where death is possible the extension either dies in the first four
steps or reaches at least two states by then.

Once two states are reached, the count cannot drop in the first $d$
steps. At least one of the next three steps is ordinary, so the count
reaches at least three by step seven, which is at most $d$. It cannot
subsequently vanish because at most two special phases remain in the
lap. Thus only a death at depth 1 through 4 needs to be excluded.

## One orientation always survives

If $u\oplus v=M$, both orientations dying would force their first
forward steps to encounter the forbidden loop, whether forced or
immediately killed. Hence, for bits $r,s$,

$$
j\equiv 2(i+1)+r,\qquad i\equiv2(j+1)+s\pmod N.
$$

The deaths occur at $i+k,j+\ell\in\{u,v\}$ with $1\le k,\ell\le4$.
Consequently $i-j\equiv\ell-k\pmod M$. But $3(i-j)\equiv s-r\pmod N$.
Since $|\ell-k|\le3$, reducing modulo $M$ forces $\ell=k$ and $r=s$.
Then $i=j$ modulo $N$ since 3 is invertible, a contradiction.

If $u\oplus v=1$, the first backward steps similarly require
$i-1\equiv2j+r$ and $j-1\equiv2i+s$ modulo $N$. The deaths at
$i-k,j-\ell\in\{u,v\}$ imply $i-j$ is within four of zero modulo $N$.
This contradicts $3(i-j)\equiv r-s$ unless $i=j$. In all cases there is
an orientation allowing nonempty growth in both directions.

## Closing the lap

Among the phases other than $i,u,v$ there is an ordinary interval of
length at least $(N-3)/3\ge4d$. Reserve exactly $4d$ consecutive phases
of it. Grow the chosen orientation forward and backward to the two
ends of this interval. Both ends have at least one reachable state.

Any prescribed pair of states can be joined through these $4d$
ordinary phases. To see this, grow inward from each end for $d$ steps.
Each set reaches size at least $M/16$ by the four-step branching
argument and subsequent growth $s\mapsto2s-1$. In a block of $d$ steps
before deletions each ordered state pair has exactly one connecting
path. One forbidden transition spoils exactly $2^{d-1}=M/2$ pairs
since it fixes $d+1$ of the $2d$ bits. From a set of $a$ states,
at most $dM/(2a)$ destinations can therefore be wholly lost.
A second block of $d$ steps from each end gives sets of size at least
$M-8d>M/2$ for $d\ge7$. They intersect at the midpoint. This supplies
a closed word for the selected edge and completes the proof.

# 10  A cut that loses arrows but covers every edge

## How far a one-lap permutation can be from closing

For $n\ge3$ the one-lap permutation on the $M=N/2$ seeds is even.
Indeed the two possible step permutations differ by flipping the
high state bit, a product of $M/2$ disjoint transpositions. This number
is even. Every phase therefore has the same sign, and the lap contains
an even number of phases. As a result any nonidentity lap moves at
least three seeds.

The lower bound is attained. At order 11, flip the Pascal middle-table
entries 132 and 276, numbered from zero. The one-lap permutation has
just the cycle $(83,731,753)$ off its fixed set. Thus 1,021 of 1,024
seeds close, yet nine unordered crossing pairs are missed. In
particular, just bounding the number of fixed seeds from below by
a large fraction does not settle the undirected coverage question.

There is also a universal forced seed. Every endpoint-bipermutive cut
separates 0 and 1. The proposal $0\to1$ forces $1\to0$ because the
other possible next label $M$ has the color of 1. Hence both proposals
belong to seed 1. Even an undirected cover requires this seed to close.
In particular a cover with $k$ whole words supplies at most $kN-1$
distinct pairs, so $k\ge N/4+1$. Any undirected solution with a
nonidentity lap must therefore have between 3 and $N/4-1$ moving seeds.

## Undirected coverage does not imply bidirectional coverage

**Counterexample.** At order 13, flip just entries 10 and 1,210 of the
Pascal middle table. Equivalently, for $0\le x<8192$ let

$$
c(x)=x_0\oplus x_4\oplus x_8\oplus x_{12}
\oplus [\lfloor x/2\rfloor\bmod 2048\in\{10,1210\}].
$$

The resulting complete bipartite graph $K_{4096,4096}$ has parameters
$\operatorname{SRG}(8192,4096,0,4096)$ and is a union of
whole cyclic words. No such union realizes both orientations of each
crossing pair.

**Proof by finite verification.** The coloring is endpoint-bipermutive.
Hence at every phase each crossing arrow belongs to a unique initial
seed, and only fixed seeds of the one-lap permutation give legal words.
For this table the return permutation has precisely one nontrivial
cycle, $(1264,1508,1504)$. In particular, the arrows proposed by
these three seeds are impossible. There are exactly $3\cdot8192=24,576$
such arrows. No pair loses both orientations.

The standalone verifier `exception.c` checks this directly. For each of
the 4,096 seeds it applies the recurrence for 8,192 steps, recording
the low state bit before each step. It prints each nonfixed seed and
its image. For each fixed seed it rereads the resulting cyclic word
and rejects same-color arrows. It marks both orientations in a bit
matrix for the 4,088 words of the minimum cover specified below.
The union contains exactly $16,777,216=4096^2$ unordered edges, the
entire cut. This proves the claim without any assumption about the
optimal number of layers. It also shows that the parity bound of three
moving seeds is sharp even among undirected-realizable cuts with
nonidentity return permutation.

## A unique minimum group at order 13

For the order-13 cut obtained by flipping Pascal table entries 10 and
1210, exactly three of the 4,096 seeds fail to close, namely 1264,
1504 and 1508. They must be omitted. Of the 4,093 remaining seeds,
2,937 have their own two-cycle and another 1,137 conflict with at
least one mandatory omission. This leaves 19 optional omissions.

There is a short certificate of the unique optimum. Remove 485 from
these 19 and partition the rest into four classes.

$$
\begin{aligned}
&\{228,1605,1608,1616,1736,2555,2810,3113\},\\
&\{234,244,2599,2795\},\\
&\{480,2536,3324\},\\
&\{501,1680,2523\}.
\end{aligned}
$$

Within each class any two seeds conflict. Thus five optional omissions
require 485. Among the remaining candidates this seed is compatible
only with $228,244,480,501,2599$. The last of these conflicts with
244, 480 and 501, while the other four are mutually compatible.
Consequently the **unique minimum group has 4,088 whole words**.
Generate one word from each seed except

$$
\{228,244,480,485,501,1264,1504,1508\}.
$$

The independent checker `omit.py` tests these claims directly on pairs
of trajectories $A,B$ by checking for an index $i$ with $B[A[i]]=i$.
Enumerating the $2^{19}$ subsets also gives the entire distribution.
For $k=0,\ldots,5$ extra omissions, the counts of groups with
$4093-k$ words are respectively $1,19,56,38,8,1$, totaling 123 covers.

```sh
./pascal -n 13 --flip 10 --flip 1210 --all
python3 omit.py
```

## A census of order-13 double flips

The program `pairscan.c` checks the one-lap permutation for each of the
$\binom{2048}{2}=2,096,128$ pairs of distinct Pascal table entries.
Exactly 94,017 pairs give the identity. Exactly 15,932 pairs move three
seeds. Among these, 62 give undirected coverage. No pair moving more
than three seeds gives undirected coverage. So exactly 94,079 pairs work
in the undirected model. These figures concern the entire two-entry
search at this order, without a restriction on the moving set.

For clarity, the scan works in coordinates moving with the Pascal
recurrence. Let $A$ shift the 12-bit state right, inserting the XOR of
its bits 0, 4 and 8 in the top bit. At phase $i$, write the state as
$A^i(z\oplus o_i)$, with $o_0=0$. Each of the two changed entries $t$
exchanges the effects of the two inputs $2t,2t+1$ to the ordinary
recurrence. Thus we first swap the two labels

$$
A^{-i}(2t)\oplus o_i,\qquad A^{-i}(2t+1)\oplus o_i
$$

in the moving coordinates, then update
$o_{i+1}=o_i\oplus(1\oplus c(i))A^{-i}(1)$. Here $A$ maps state 1
to the high-bit vector. The scan stores the inverse permutation so a
swap requires exchanging only two array entries.

The characteristic polynomial is $(1+z)^{12}$ over the binary field,
so $A^{16}=I$. The unperturbed offset returns to zero by Pascal closure,
and each altered forcing bit in the first half has a matching alteration
4,096 positions later with identical $A^{-i}(1)$. The final offset
therefore vanishes. The nonfixed keys of the inverse permutation are
exactly the moving seeds. If seed 1 moves or more than 2,047 seeds
move, the necessary tests above exclude a cover. For every other
nonidentity case the program follows the moving seeds in ordinary
coordinates and searches for mutually reversed proposals. It can
reject a candidate as soon as it finds such a pair in a square prefix
of the arrow matrix. Acceptance requires checking the entire square.

The 62 successful nonidentity cases are tabulated by their two
addresses and number of moving seeds in `results/undirected13.txt`.
The independent compressed calculation in Section 13 checks each of
them. The minimum sizes across these cuts range from 4,081 to 4,090.

```sh
make exception pairscan pascal
./exception
./pairscan | diff -u results/undirected13.txt -
python3 -B tests/check13.py
```

## A counterexample to reflection symmetry

Consider the order-10 Pascal table $g$ on the 256 middle labels.
Let $A$ flip entries 48, 124 and 252, and $B$ flip entries 3, 131
and 207. These index triples are related by $t\mapsto255-t$.
As the Pascal coloring at this order has even Hamming weight in
its coefficient vector, it is unchanged by complementing all label
bits. Consequently $c_B(i)=c_A(1023-i)$.

For $A$, every seed closes. For $B$ the moving set is exactly

$$
\{68,78,81,91\}+\{0,32,128,160\},
$$

where the plus denotes pairwise integer sums. Each moving seed is
sent to its bitwise XOR with 31. This reversed cut misses 296
unordered crossing pairs. For example $7\to20$ is proposed by
seed 100 and $20\to7$ by seed 206, both of which move.
Thus reversing the label order can destroy coverage altogether.

The short verifier `moving.py` checks both examples by direct
one-lap evaluation from every seed. It reconstructs the integer
from each closing path and rereads all its windows. For nonclosing
paths it forms the matrix of lost arrows and counts pairs losing
both directions.

## Search checks

Using the mandatory seed-1 test, `./partitions -n 7 -u` searches all
$2^{31}$ normalized endpoint-bipermutive tables at order 7. The
only successful one is the Pascal table `0x33cc33cc`. The test
enumerates endpoint-bipermutive colorings only. For each surviving
table, simulate every seed. Record arrows of nonclosing seeds,
rejecting immediately when both orientations of a pair are recorded.

The `-k` mode instead enumerates the distinct ways to flip exactly
$k$ entries of the Pascal middle table, including entry zero.
The number of inputs in a row is $\binom{2^{n-2}}{k}$.
Each cell of the table below is the number of successful flip sets.
For each search shown, undirected coverage and bidirectional
coverage give the same set. A dash denotes an unreported search.

| Order | Two flips | Three flips | Four flips |
|---:|---:|---:|---:|
| 8 | 2 | 0 | 0 |
| 9 | 286 | 854 | 3,692 |
| 10 | 1,268 | 10,515 | — |
| 11 | 6,026 | — | — |

At order 8 the two successful pairs are $\{7,23\}$ and
$\{40,56\}$. Neither consists of successful individual flips.
No five- or six-flip set works at this order either. At order 10
exactly one successful triple has an unsuccessful reflection,
namely the triple of $A$ above.

For example, the following commands reproduce and compare the
order-10 triple lists. Each line contains a sorted tuple of indices.

```sh
./partitions -n 10 -k 3 > both.txt
./partitions -n 10 -k 3 -u > undirected.txt
cmp both.txt undirected.txt
wc -l both.txt
```

# 11  Nonlinear cuts from Pascal switches

Put $d=n-1$, $m=d-1$, $N=2^n$, $Q=2^a\le d<2Q$, and $R=4Q$.
Read each truth-table address as an $m$-bit integer, low bit first.
Let $c_0$ be the Pascal coloring, so its label bits have coefficients
given by $(1+z)^d$ modulo two. For a set $J$ of addresses change the color to

$$
c(x)=c_0(x)\oplus [\lfloor x/2\rfloor\bmod 2^m\in J].
$$

**Theorem.** For every $n\ge8$ some nonempty $J$ gives a nonlinear
cut with all crossing arrows realizable. Moreover for all $Q\ge32$
there is a set of at least

$$
\frac{2^m}{16Q(128Q^2+1)}
$$

addresses such that **every subset** gives a solution, including
the empty subset. This gives at least $2^{\Omega(N/n^3)}$ different
numbered cuts. All but the empty switch set in this construction
give nonlinear colorings. Exchanging the colors does not identify any
of these cuts.

The proof below uses a sufficient test on $O(n)$ phases. It applies
even when the full sweep of $2^n$ phases cannot be run. The bounds
concern numbered cuts, all isomorphic as abstract graphs. Section 12
sharpens the asymptotic count using a common prefix.

## A pure block and its transpositions

Let $D=1+T$ over $\mathbb F_2$, with $T$ shifting one position forward.
The state consists of the next $d$ word bits, so at position $i$ the
linear step appends one bit according to

$$
D^d w_i=u_i.
$$

Write the step as $A v+u_i e$, with $e$ the highest unit vector and
$A$ the zero-forcing step. The low coefficient of $(1+z)^d$ is one,
so $A$ is invertible. It satisfies $(A+I)^d=0$ by the recurrence.
The states $v,Av,\ldots$ expose the $d$ original bits in their successive
low bits, so a homogeneous trajectory is determined by its first $d$
bits. In particular $A^{2Q}=I$.

Consider a block of $R$ positions with forcing

$$
u_h(i)=1\oplus h\oplus c_0(i),\qquad 0\le i<R,\qquad h\in\{0,1\},
$$

extended periodically. This is the original Pascal forcing restricted
to any aligned block, with $h$ the contribution from higher position bits.
Every seed returns after $R$ steps. Indeed the binomial functions
$E_b(i)=\binom{i}{b}\bmod2$ have $D E_b=E_{b-1}$, and bit $j$ is
$E_{2^j}$. All terms in $u_h$ have index at most $R/2=2Q$, so each
lifts under $D^d$ by adding $d$ to its index, still strictly below $R$.
Thus a periodic particular solution exists. Differences of solutions
are homogeneous and $A^R=I$.

Let $B_{i,h}$ take a seed to its affine state at phase $i$ of such
a block. It has linear part $A^i$. Now change the **feedback** table
on $J$, keeping the forcing $u_h$ unchanged for the moment.
At each phase, just before the original step, this swaps states
$2t,2t+1$ for every $t\in J$. In coordinates following $B_{i,h}$
these are the transpositions with unordered endpoints

$$
\mathcal E_{i,h}(t)=
\{B_{i,h}^{-1}(2t),\ B_{i,h}^{-1}(2t+1)\}.
$$

Since $B_{R,h}=I$, their ordered product is exactly the nonlinear
block permutation $P_h$ on seeds. This identity requires no assumption
on how often the changed addresses are encountered.

## A sufficient test

Restrict $J$ to multiples of $2R=8Q$. Suppose all the pairs
$\mathcal E_{i,h}(t)$ for $0\le i<R$, $h=0,1$, $t\in J$
are disjoint or identical. Their transpositions commute. Therefore
$P_0,P_1$ are commuting involutions, allowing the identity.

Divide the full lap into aligned groups of four blocks. Each group
contains an even number of each value of $h$, because the high-bit
contribution is affine in the two low bits of the block number.
Thus without changing the forcing, each group acts as the identity.

It remains to change the **forcing** from $1\oplus c_0(i)$ to
$1\oplus c(i)$. An address $t\in J$ flips this forcing at positions
$2t,2t+1$ and again half a lap later. Both pairs occur at the first
two steps of groups since $2t$ is divisible by $4R$ and $N/2$ is
also divisible by $4R$ for $n\ge8$. There is at most one pair per group.

Write $g$ for the changed middle table and $s$ for the current state.
Flipping both forcing bits has exactly the effect of first applying
a fixed involution $V$ to the state and then running the two unchanged
steps. For $b=\lfloor s/2\rfloor$ its action is

$$
s_1\gets s_1\oplus1,\qquad
s_0\gets s_0\oplus1\oplus g(b)\oplus g(b\oplus1),
$$

with all other bits unchanged. Indeed the first appended bit agrees
with the one produced by the flipped forcing. The states after this
step differ only at the low bit, compensating the second forcing flip.
Applying $V$ twice cancels since the two table addresses exchange.
Hence each modified group acts as $V$, independent of the two forcing
bits and all high position bits. Exactly $2|J|$ groups are modified.
The lap therefore closes for every seed. All crossing arrows occur.

## How many addresses can pass the test?

There are $U=2^m/(8Q)$ aligned addresses. First discard an address if
two of **its own** phase pairs intersect without being identical.

For any pair at phase $i$ the XOR of its endpoints is $A^{-i}e_0$,
where $e_0$ is the lowest unit vector. Consequently phases at distance
divisible by $2Q$ are harmless, even across choices of $h$. Intersecting
pairs then coincide.

Phases at distance $Q$ or $3Q$ cannot intersect for a fixed address.
Swap their order modulo $R$ so the distance is $Q$. An intersection
would give affine trajectories $w,w'$ starting at the same seed with
forcing $u_h,u_{h'}$ and the same middle pattern at phases $i,i+Q$.
Since their difference has zero initial state,

$$
w'_l\oplus w_l=(h\oplus h')E_d(l).
$$

Thus on $l=i+1,\ldots,i+m$ the sequence $D^Qw_l=w_l\oplus w_{l+Q}$
equals $(h\oplus h')E_d(l+Q)$. Apply $D^{d-Q}$. On $Q-1$ consecutive
positions this yields

$$
u_h(l)=(h\oplus h')E_Q(l+Q).
$$

The left side changes across every aligned even-odd pair, since the low
Pascal coefficient is one. The right side is constant across such pairs
since $E_Q$ is bit $a$. A run of $Q-1\ge3$ positions contains such a
pair, giving a contradiction.

For every remaining phase difference $\Delta$ put
$k=2^{v_2(\Delta)}\le Q/2$. The affine transformation from one of the
two states to the other, following the same seed, has linear part
$A^\Delta$. An intersection at the same address would therefore require

$$
(A^\Delta-I)(2t+b)=\text{a fixed vector}
$$

for some specified incoming and outgoing low bits $b,b'$. There are
four choices of these bits. The kernel consists of states of period
dividing $k$, since the order of $A$ divides $2Q$ and
$\gcd(2Q,\Delta)=k$. Such a state is determined by its first $k$ bits.
The first $a+4$ bits of $2t+b$ are fixed by alignment and $b$.
Consequently at most $2^{\max(k-a-4,0)}$ aligned addresses can solve
each equation. This follows by subtracting any one solution.

For $k=Q/2$ there are at most $32Q$ unordered phase pairs including
the choices of $h,h'$. Indeed each of the $8Q$ phase labels has four
such time differences modulo $4Q$ and two choices of the other forcing.
For smaller $k$ use the crude upper bound $32Q^2$ for all unordered
phase pairs. For $Q\ge32$ this discards at most

$$
8\cdot2^{Q/2}+128Q^2\,2^{\max(Q/4-a-4,0)}<U/2.
$$

To see the last inequality, use $U/2\ge2^Q/(32Q)$. At $Q=32$ the
two terms sum to 655,360, below 4,194,304. Under doubling $Q$ both
ratios to $2^Q/(32Q)$ decrease, since the exponents in the numerator
increase by at most $Q/2$ and $Q/4$ respectively while the polynomial
factors increase by at most eight.

Finally, greedily take a remaining address and discard all others whose
pairs touch any of its pairs. There are at most $16Q$ endpoints to
protect and, for each endpoint and each of $8Q$ phase labels, a unique
address using it. Each choice removes at most $128Q^2+1$ addresses
including itself. This proves the claimed lower bound. Every subset
of the retained set passes the test. Its nonempty subsets give functions
whose difference from the Pascal table has positive weight below $2^{m-1}$,
impossible for a nonzero affine Boolean function. The same weight bound
excludes identifying two subsets by color exchange.

## The finite orders

The test above works directly at $11\le n\le32$ with the respective
single addresses

~~~
192 64 128 320 192 64 128 128 128 128 128
256 256 128 128 128 128 128 128 640 384 128
~~~

At $n=8,9,10$ the single addresses 32, 64, 128 are verified by a direct
full-lap check of all seeds. At $n=6$ the same central construction
works with address 8. The mirror address $2^{m-1}-1$ works at these
four orders as well. A normalized exhaustive search at $n=7$ found
only the Pascal table. The existence result for $n\ge8$ uses no
assumption about that search.

# 12  How many table entries can vary independently?

The general counting argument for commuting transpositions loses
a polynomial factor in the window width. Here we improve the result to

$$
\#\{\text{numbered cuts}\}\ \ge\ 2^{\Omega(N/(n\log n))}.
$$

In fact the independent choices are individual addresses in a single
table. The proof uses short marker strings. All indices within an
address below are in reading order, starting at its least significant
bit. Write $d=Q+r$, $Q=2^a$, $0\le r<Q$, $m=d-1$, $R=4Q$ as before.

## When the low bits of the forcing have short period

Suppose first $0\le r<a$ and $a\ge3$. Every position bit participating in the
Pascal color either has index at most $r$ or at least $Q$. This follows
by expanding $(1+z)^d=(1+z^Q)(1+z)^r$ over the binary field.
On aligned intervals of length $4Q$ the high part is constant.
Use two identical blocks of length $2Q$. An affine trajectory returns
after either block, since the low forcing has binomial indices at most
$2^r$ and $d+2^r<2Q$ for $a\ge2$ in this range.

Choose addresses that all begin with $a+1$ zeros and have no nonempty
proper suffix equal to a prefix of any chosen address, themselves
included. No seed can undergo two switches at different phases of the
same block in the unmodified affine coordinates. Indeed, order the two
phases around the circle so the forward separation $k$ lies in $[1,Q]$.
For $k<m$ the two middle strings would overlap, violating the suffix
condition. If $k\ge m$ then $r\le1$.

* For $r=0$ the two halves of the word differ by the alternating forcing
  $w_{i+Q}+w_i=1+h+i_0$, where $h$ is the constant high part.
  Separation $Q$ would give equal zero prefixes in both halves.
  At separation $Q-1$ compare the first two middle bits of the first
  occurrence with bits two and three of the second. Both cases force
  two consecutive zeros in the alternating forcing.
* For $r=1$ the only remaining separation is $Q$. The XOR of the
  two halves has three consecutive zeros. Applying $D$ gives two
  consecutive zeros of the forcing. Here the low part is $i_0+i_1$,
  so **two** consecutive zeros could occur across a pair boundary.
  With four prefix zeros one gets three consecutive forcing zeros,
  which is impossible since an aligned even-odd pair always differs.

Thus for $a\ge3$ each block is an involution. Two equal blocks cancel.
A switch at a multiple of $2Q$ flips the external forcing on the
first two positions of such a two-block interval, including the repeated
pair half a lap later. The same fixed involution $V$ from the preceding
proof accounts for each pair, so the complete lap closes.

For large $a$, use all strings beginning with $a+1$ zeros followed by a
one, ending in one and containing no further run of $a+1$ zeros.
A shorter overlap ends in a one against a zero. A longer one would
create another such run. Among the $2^{m-a-3}$ strings with the prescribed
ends, at most a fraction $m/2^{a+1}$ have another run by a union bound.
Here $m=Q+r-1\le Q+a$, leaving $\Omega(2^m/Q)$ independent addresses.

### Why the two six-bit-window exceptions work

Take $n=6$, $Q=4$, $d=5$, $m=4$, and the single address 8.
Its string is $0001$ in reading order. To handle the shorter three-bit
prefix at this order, use equality of the *whole* string at separation
$Q$. It gives four consecutive zeros in the XOR of the halves. This
is the only place where the preceding proof needs adjustment.
The address 7 gives $1110$, also with no proper overlap. The external
forcing now flips the **last** two steps of the interval. This has the
effect of a fixed involution on the output state. Its second-highest
bit flips and its highest bit flips by
$1+g(b)+g(b\oplus2^{d-2})$, where $b$ encodes the low $d-1$
bits of that output. Indeed the first changed bit enters the second
step as the highest input bit, changing the table address accordingly.
This involution also appears twice and cancels. The same argument
applies at every $d=Q+1$ for the addresses $2^{m-1}$ and $2^{m-1}-1$
separately. Their union need not work, as the two strings can overlap.

## Long forcing periods and a small set of possible masks

Now assume $r\ge a$ and $a$ sufficiently large. Return to the two
affine blocks of length $R$ with forcings $u_h$. For a fixed seed,
changing $h$ changes its trajectory by $E_d$, the solution to
$D^d E_d=1$ with the first $d$ bits zero. Also

$$
w(i+2Q)+w(i)=D^{2Q-d}u_h(i)=H(i),\qquad
H=\sum_{\substack{0\le j\le a+1,\ j\subseteq d \\2^j\ge 2Q-d}}
E_{d+2^j-2Q},
$$

where $j\subseteq d$ denotes bitwise inclusion. This follows by the
binomial basis identity $D E_b=E_{b-1}$. The function $H$ is independent
of both the seed and $h$. In particular the four masks
$0,E_d,H,H+E_d$ suffice to account for changing $h$, shifting by $2Q$,
or doing both.

**Factor bound.** The four masks together have at most $32b$ different
strings of length $b$ at arbitrary starting positions. Let $B$ be the
smallest power of two at least $b$. On aligned blocks of length $B$
the terms with $2^j<B$ have indices less than $B$, hence always repeat
the same pattern. The remaining indices all reduce to $d\bmod B$.
Each corresponding binomial term restricts to either zero or the pattern
$E_{d\bmod B}$ by the binary digit rule. The same holds for $E_d$.
There are therefore at most four aligned patterns, giving at most
$16B\le32b$ factors across two consecutive blocks and all offsets.

If two transpositions intersect at phases congruent modulo $2Q$, they
are identical because they have equal XOR directions. Otherwise choose
the order so their separation modulo $2Q$ is $1\le k\le Q$. For each
of their common seed's two middle strings, the second is seen starting
$k$ places into the first trajectory, up to XOR with one of the four
masks. This statement remains true around the wrap since both blocks
are periodic of length $4Q$. We will rule out all these intersections.

## Selecting a common prefix

Set $L=a+3$, $s=\lceil\log_2 L\rceil+12$ and $S=L+s$.
Choose a common prefix of $L$ zeros followed by a string $p$ of
length $s$. This ensures alignment modulo $8Q$. Choose $p$ so that for
every $k=1,\ldots,s$, the XOR of $p$ with a copy delayed by $k$ and
zero-padded at the start is **not** a length-$s$ mask factor.
Each of these maps of $p$ is invertible by forward substitution.
At most $32s^2<2^s$ strings are excluded for large $a$.

For $1\le k\le L$, compare the positions occupied by $p$ in the
first address to the corresponding earlier positions in the second.
The latter supply the delayed copy, or all zeros for $k\ge s$.
Thus no overlap at these separations is possible.

For larger $k$ take an otherwise uniformly random address with this
fixed prefix. Put $b=\min(S,m-k)$. Discard the address if its segment
at offsets $k,\ldots,k+b-1$ equals the first $b$ bits of the prefix
XORed with **any** permitted mask factor. For $b=S$ the segment
contains at least $\min(k,S)$ fresh random bits. The total discarded
fraction from such separations is at most

$$
32 S(2^{-L}+Q2^{-S}).
$$

For $b<S$ there are at most $S$ possible separations and all compared
bits are fresh for large $a$. Since $b\ge r-1\ge a-1$, these cost at
most $32S^2 2^{1-a}$. The two bounds sum to less than $1/2$ for all
sufficiently large $a$, since $S\le2L$ eventually and $2^s\ge4096L$.
Every remaining address is compatible with every other, including
itself. There are at least $2^{m-S-1}=\Omega(N/(n\log n))$ of them.

This gives a constructive proof. One can enumerate a marker and test
each proposed address using only polynomial work in $n$. Checking
every pair of retained addresses is unnecessary.

## A limit on this commutation argument

For $d>Q$ the directions $A^{-i}e_0$ for $0\le i<2Q$ are distinct.
Indeed $e_0,Ae_0,\ldots,A^{d-1}e_0$ span the state space by their
successive leading bits. Their common period cannot divide $Q$,
since the $d$ initial bits of a homogeneous word are arbitrary.
It divides $2Q$. Thus for a fixed $h$ the $2Q|J|$ pairs at these
phases must all be disjoint under the sufficient test, so
$|J|\le N/(8Q)$. For $d=Q$ the period is $Q$ and the analogous
bound is $N/(4Q)$. The marker construction is within a logarithmic
factor of these bounds in window width. This upper bound applies only
to the sufficient test. Other solutions may use noncommuting exchanges.

## A single explicit switch for every order from eight on

**Theorem.** For every $n\ge8$, changing just the Pascal entry
$2^{n-3}$ gives bidirectional coverage. Changing just $2^{n-3}-1$
also works. These two changes are considered separately.

The addresses read $0^{d-2}1$ and $1^{d-2}0$ in window order.
Unlike the preceding sufficient test, the proof allows transpositions
to intersect without coinciding. Their intersections have a very
particular form.

For $n=8,9$ verify the two switches by direct simulation of every seed.
For $10\le n\le64$ verify that **eight** consecutive aligned pure
blocks, using the changed feedback but the original forcing, compose
to the identity. In each eight-block group the high contribution is
$h(q)=b\oplus c_0(qR)$ for $0\le q<8$. For each $b=0,1$ start with
the identity permutation on the union of the endpoints of
$\mathcal E_{i,h}$. For $q=0,\ldots,7$ and then $i=0,\ldots,R-1$
exchange the owners of the two endpoints for $h=h(q)$. The final owner
of each endpoint is itself. This finite check is implemented independently
of the product algorithm in Section 13 by `tests/central.py`. The external
forcing correction is given at the end of the proof.

We now prove the eight-block identity for $n\ge65$. For $r<a$ the
short-period argument above applies directly to the first address,
which has no proper overlap. Complementing the trajectory exchanges
the two patterns and preserves the affine forcing, since $D^d1=0$.
This conjugates the pure permutations for the two choices. We can
therefore concentrate on the first address with $r\ge a\ge6$.

### Possible intersections

Write $S=2Q$, $F=S-d$. Split each pure block into two halves of
length $S$. At any fixed seed the four possible trajectories, indexed
by the forcing choice $h$ and the half $\tau$, differ from the first
by the masks
$$
h E_d+\tau H,\qquad h,\tau\in\{0,1\}.
$$
Indeed $w(i+S)+w(i)=H(i)$ as above. The masks have period dividing
$S$, though $w$ itself may need $2S$. Both halves use the same
exchange direction at a given relative phase.

Consider two transpositions with a common seed and phases distinct
modulo $S$. Order the phases around this circle and write them as
$i,i+k$, where $1\le k\le Q$. A shift by $S$ across the boundary
can be absorbed in the second mask. Denote the two corresponding
trajectories by $w$ and $w'=w+U$, where
$U\in\langle E_d,H\rangle$. Both middle patterns must equal
$0^{d-2}1$. Put $s=i+d-1$. Then $U$ is one at $s$ and is zero on
the preceding $d-k-2\ge r-2$ positions. Also $w'$ is zero from
$s$ through $s+k-1$.

Each term of $U$ after cancellation is $E_{P-F}$ for a power of
two $F\le P\le S$. Suppose the smallest such $P$ were below 8.
Then $U$ has a one at every position congruent to $P-F$ modulo
$Q/2$. Indeed terms with larger powers up to $Q/2$ vanish there
by reduction modulo their power. The terms with powers $Q,S$ also
vanish since their required low part $Q-F$ exceeds
$Q/2+P-F$. This contradicts the run of at least $r-2\ge Q-6$
zeros.

So every aligned eight-bit block of $U$ is either zero or the pattern
$E_{d\bmod 8}$. Because $s$ follows at least four zeros,
$s\bmod 8=d\bmod 8$. Any extra set bit in this three-bit residue
could be cleared, giving a preceding one at distance 1, 2 or 4.
In particular $i\equiv1\pmod8$. For $0\le j\le3$ we have

$$
U(s+j)=\binom{S-d-1}{j}\bmod 2.
$$

Indeed $d\bmod8$ must be a bitwise subset of $(d+j)\bmod8$,
which is equivalent to adding $j$ without a carry. On crossing the
block boundary the new residue is too small, giving zero in either
possible block. The low bits of $S-d-1$ are the complement of those
of $d$.

If $k\ge4$, then $w=U$ at $s,\ldots,s+3$ and $w$ vanishes from
$i+1$ to $s-1$. Thus $D^d w$ at $i+1,i+2$ gives the coefficients
of degrees 2 and 3 of
$(1+x)^d(1+x)^{S-d-1}=(1+x)^{S-1}$. Both are one. This is impossible
since these positions are an aligned even-odd pair, with different
forcing bits.

Consequently $k\le3$. Now $U$ has at least $d-5>Q$ consecutive zeros.
If its smallest power $P$ were below $Q$, every position congruent
to $P-F$ modulo $Q$ would give a one by the same digit argument.
The single term $E_r$ alone is excluded by its period $Q$.
Thus the only possibilities are
$E_d$ and $E_r+E_d=E_d(\cdot+Q)$. The first has a gap longer than $Q$
only before $s=d$ modulo $S$, the second only before $s=d+Q$.
Hence **every intersection of distinct directions starts at phase
1 or $Q+1$**, with the corresponding difference mask.

### Why the exchanges cancel

At phases $1,2,3,4$ and separately at $Q+1,\ldots,Q+4$, regard equal
masks as a single class. Different masks at the same phase give
disjoint transpositions. Otherwise their difference would vanish
throughout the $d-1$ middle positions. A nonzero mask with a term
below power $Q$ cannot have that long a gap. Each of $E_d$ and
$E_d(\cdot+Q)$ has a one inside each of these middle intervals,
at a position congruent to $d$ or $d+Q$, respectively. The same
holds for $E_r$, which has a one every $Q$ steps at residue $r$.
Here $r\ge6$ ensures the intervals contain the stated positions.

At either starting phase $i$, a class can meet only its partner
differing by the mask just found, if present. Take the two endpoints
of the transposition at $i$. In the partner trajectory the middle
bits are all zero, since the mask changes the final one to zero.
The low bit still takes the two different values. The first appended
bit therefore equals one for exactly one endpoint. For the other,
the state becomes all zero and the next two forcing bits differ.
Its first appended one thus occurs at the second or third step.
These are precisely the two intersections with later transpositions
of the partner class. Each uses the endpoint whose low bit is zero
at that later phase. No later transposition can meet two centers,
since its partner class is determined and its other endpoint has
low bit one.

It follows that the distinct exchanges form isolated edges and
three-edge paths. On a path let $C$ denote the middle exchange and
$B$ the product of the two outer ones. Both are involutions and
$CB$ is a four-cycle. If $H=0$, the halves repeat the same exchanges
and each path sees the same involution twice. If $H=E_d$, the two
halves exchange the classes, so the two block types give $CB$ and
$BC$. In all other cases $H$ and $E_d$ are independent. Each class
occurs once among the four choices of $(h,\tau)$. When the partner
classes have different $h$, a block acts by $C$ or $B$ according to
$h$. When they have the same $h$, one block type acts by $CB$ or
$BC$ and the other by the identity.

In eight aligned blocks each $h$ occurs 0, 4 or 8 times. This settles
isolated edges and the four-cycle case. In the remaining case,
if the lowest bit of $q$ is absent from $h(q)$, consecutive equal
involutions cancel. Otherwise each pair acts by $CB$ or its inverse.
Over four pairs the choices are constant or equally divided, because
they depend affinely on the other two bits. Their product is the
identity in either case.

Finally $8R$ divides $N/4$ for $n\ge10$. The external forcing flips
for the first address occur at the first two positions of two such
groups, giving the same involution $V$ twice. For the other address
they occur at the last two positions of two groups, giving the output
involution described for order six twice. Thus both complete laps
close. This proves the theorem.

For example, `./construct -n8 -f32 | ./realize -n8` generates the 128
words and checks $\operatorname{SRG}(256,128,0,128)$. Replacing 32
by 31 selects the second cut. The same rule generates a word directly
from any seed using just the window recurrence of Section 5.

# 13  Exact closure without visiting every position

A fixed list of $k$ changes to the Pascal table determines a coloring
on $2^n$ vertices. It is natural to ask for a decision algorithm measured
in $n$ and $k$, since the large table itself need never be stored.

**Theorem.** For arbitrary distinct changes, both bidirectional and
undirected coverage can be decided in time and space polynomial in $n$
and $k$. One can recover the entire moving part of the one-lap
permutation, and even list all uncovered unordered crossing pairs, in
the same complexity class. This concerns the compact input and output.
Printing a full word would already cost $2^n$ bits.

Use the block notation of the switch proof. No alignment, separation
or commutation condition is imposed. Write $N=2^n$, $d=n-1$,
$Q=2^{\lfloor\log_2 d\rfloor}$ and $R=4Q$. Assume $n\ge3$.

## An affine contribution and a short list of exchanges

Let $A$ be the homogeneous Pascal step and $e_0$ the lowest unit vector.
In one block keep a moving coordinate $z$ with current state

$$
v_i=A^i(z\oplus o_i),\qquad o_0=0.
$$

At phase $i$ swap the two coordinate values
$A^{-i}(2t)\oplus o_i$ and $A^{-i}(2t+1)\oplus o_i$ for each changed
address $t$. Then update

$$
o_{i+1}=o_i\oplus b_i A^{-i} e_0,
$$

where $b_i$ is the actual external forcing bit, including any external
change at this position. This works since $Ae_0$ is the highest unit
vector. The swaps change the feedback value on exactly the desired
inputs. An inverse dictionary accumulates them by just exchanging
two entries, deleting any fixed entries. An inverse step is a bit
shift with the lost bit recovered by the parity of the mask.

Since $A^R=I$, the block acts on its input by a permutation moving at
most $2kR$ labels, followed by XOR with $o_R$. There are only two
regular block types, according to the higher contribution $h$ to the
Pascal color. Both have final offset zero by the affine block proof.
Only blocks containing an external change are exceptional. There are
at most $2k$ such blocks because $2t,2t+1$ lie together, and the same
is true of the corresponding pair half a lap later.

## Exact products over exponentially many blocks

Represent an action by $(p,s)$ for $x\mapsto p(x)\oplus s$, storing
only the nonfixed part of $p$. Following it by $(q,t)$ gives offset
$s\oplus t$ and a permutation with support contained in

$$
\operatorname{supp}(p)\ \cup\
\big(\operatorname{supp}(q)\oplus s\big).
$$

It suffices to evaluate the product on that union. Every run of
regular blocks acts only on the union of the supports of the two regular
types. Splitting any interval at its exceptional blocks thus bounds
the permutation support of **every interval** by $O(R k(k+1))$,
even when some intermediate offsets are nonzero.

For each power-of-two length in blocks, cache the two regular products
over aligned intervals. In the first half of a parent interval the
higher contribution is unchanged, and in the second it is toggled by
the Pascal coefficient of the newly exposed position bit. This gives
both products from the preceding level. Cache separately each aligned
interval that contains an exceptional block. There are at most $2k$ per
level. At the top, the offset is zero because every extra forcing pulse
has an identical copy $N/2$ later and $A^{N/2}=I$. The stored permutation
is precisely the return map. Its nonfixed keys give all the moving seeds.

There are $O(n)$ levels. All keys use $O(n)$ bits and each dictionary
has polynomial size, so even scanning dictionaries linearly would give
polynomial bit complexity. The implementation uses Python integers and
dictionaries. A prefix jump to a chosen phase uses at most one cached
interval of each size followed by less than one block of direct steps.

## Recovering every lost undirected pair

Let $B$ be the moving seeds. Only arrows owned by these seeds can be
lost. The number of phases is exponential, so listing their arrows
directly would defeat the preceding reduction.

Propagate the set $B$ down the cached decomposition, starting from the
whole interval. At each split give the left child the input set and the
right child its image under the left product. At the same level merge
nodes of identical regular type by taking the union of their inputs.
Keep exceptional nodes separate. These unions are exact since equal
types perform identical deterministic operations at every relative
position.

The input sets remain polynomial in size. Between any two consecutive
exceptional blocks, each start state either stays outside the common
regular support and never changes, or remains inside that support.
Thus in this whole run there are at most $|B|+4Rk$ distinct block-start
states from the moving seeds. There are at most $2k+1$ runs plus the
exceptional blocks. At the leaves, simulate each input through one block
to collect the set $Y$ of all labels ever proposed by a moving seed.
This set is still polynomial in size.

If a crossing pair is uncovered then **both** its endpoints belong to
$Y$, because each must be proposed by a moving seed in the reverse
direction. Jump to every position in $Y$, determine the actual proposals
of $B$ there, and retain mutually reversed pairs. There are no false
positives since the prefix jumps use the actual positions. This completes
the algorithm.

## Reproduction

```sh
python3 sparse.py -n 13 -u -m 10 1210
python3 sparse.py -n 10 -u -m 3 131 207
python3 sparse.py -n 1024 --central
```

The first example returns a single 3-cycle and zero lost pairs. The
second misses 296 pairs. The last checks one specific switch at order
1,024. The formal word length there is $2^{1024}$ bits.

For every order from 8 through 512, and also order 1,024, the single
central address $2^{n-3}$ passed the exact test. This provides a
numerical check on the general theorem of Section 12.

The tests compare the full permutation, the entire set of proposed
targets of moving seeds, intermediate states and uncovered pairs with
direct simulation over all small tables through order five and sampled
larger tables. The order-13 example also has a separate C reconstruction
that never uses the compressed representation.

# 14  How many Pascal words can be omitted?

Let $d=n-1$, $N=2^n$ and $M=2^d$. The Pascal cut has exactly $M$ legal
words. Let $a_d$ be the largest number that can be omitted while still
covering every unordered crossing pair. Equivalently, it is the independence
number of the seed graph with looped vertices excluded.

**Theorem.** As $d$ tends to infinity through all integers,

$$
\log_2 a_d=d-\Theta(d/\log d).
$$

Thus the minimum cover has size $M-a_d=(1-o(1))M$. Although almost every
word is needed, the number one can omit exceeds $M^{1-\epsilon}$ for
every fixed $\epsilon>0$ and all sufficiently large $d$. The elementary
edge count only forces $M/2$ words. The improvement comes from correlations
between windows at many different positions.

## Reducing to short blocks

Put $m=\lfloor\log_2 d\rfloor+1$, $P=2^m$, $B=P/2$, so $B\le d<P$.
Assume $d>m$. Write $f_j=\binom d j\bmod 2$ and let $c$ be the Pascal
color. Every legal word has form $w=w^*+z$ with binary addition,
where $w^*$ is the particular solution and $z$ ranges over the
$d$-dimensional kernel of $(1+T)^d$ from the affine-cut proof.
Every such $z$ is $P$-periodic since $(1+T)^P=1+T^P$. Also any $d$
consecutive bits determine it by the recurrence in both directions.

The particular solution takes **at most four different patterns** on
aligned blocks of length $P$. Indeed with $i=qP+r$, $0\le r<P$, put
$p=q\bmod 2$ and $\beta=\sum_{j=m}^d f_j i_j$, where $i_j$ is bit $j$
of $i$. In

$$
w^*(i)=e_d(i)+\sum_{j:f_j=1}e_{d+2^j}(i),
\qquad e_k(i)=\binom i k\bmod 2,
$$

the terms with $j<m$ have index less than $2P$ and so depend only on
$r,p$. Those with $j\ge m$ sum to $e_d(r)\beta$ by the binary digit rule
for $e_k$. Thus $r,p,\beta$ suffice. This compression is the key to
both bounds.

An omitted family is valid exactly when there are no two arrows $i\to j$
and $j\to i$ among its words, even in one word. Indeed every crossing
arrow has a unique owner and the two orientations are the only ways to
cover the unordered pair.

## Upper bound

Put $u=\lceil\log_2 m\rceil$, $H=2^u$ and assume $m+u<d$.
Restrict attention to input labels with $q\bmod H\ne H-1$.
Group them by $(r,q\bmod H,c(i))$. All $2P(H-1)$ types occur since
the top coefficient $f_d=1$ and the top bit is still free.
The color together with $r$ fixes $\beta$. On passing to the next
$P$-block we can calculate the change in $\beta$ since incrementing $q$
cannot carry beyond its known low $u$ bits. Therefore, for a given word,
the **entire output label** depends only on the source type. The window
has length $d+1\le P$ and meets at most two blocks.

Keep the arrows between types for which the targets also satisfy the
restriction. This directed graph is bipartite by color and has no opposite
arrows. In fact, if types $A,C$ sent arrows to each other, let $j$ be the
actual output from $A$ in the first word and $i$ the actual output from
$C$ in the second. Then $i$ has type $A$, $j$ has type $C$, and the
words supply $i\to j$ and $j\to i$. Hence there are at most
$P^2(H-1)^2$ distinct directed type pairs.

For each residue $r$ let $s_r$ count the different cyclic blocks
$z[r,\ldots,r+m+u-1]$ among the omitted words. For each of the
$2(H-1)$ source types at $r$, the low $m+u$ output bits take exactly
$s_r$ values, since a fixed pattern is added. At most $P$ of them fail
the target restriction. The remaining values give different types, so

$$
2(H-1)\sum_{r=0}^{P-1}(s_r-P)\le P^2(H-1)^2,\qquad
\frac1P\sum_r s_r\le\frac{P(H+1)}2.
$$

Let $k=\lfloor d/(m+u)\rfloor$. Split any $d$ consecutive bits into
$k$ full blocks of length $m+u$ and a remainder. Count possible
concatenations by multiplying the block counts and allowing every
remainder. Taking base-two logs, averaging over the $P$ starting
positions and using concavity of the logarithm gives

$$
\log_2 a_d\le d-k\log_2\frac{2H}{H+1}
=d-(1-o(1))\frac{d}{\log_2 d}.
$$

This bound applies whenever $a_d>0$.

## Lower bound by nested sets of residues

We construct a large family whose arrows progress to successively
smaller sets of residues. Once they reach the smallest set, we fix
enough bits to prohibit reciprocal arrows there. All estimates below
are for sufficiently large $m$.

Set $L=\lceil\log_2 m\rceil$, $K=3L$, $Q=2^K$ and $b=2^{L-4}$.
Thus $m/16\le b<m/8$ and $Q$ is of order $m^3$. All block sizes are
powers of two and $b$ divides $Q$ which divides $B$. For $1\le j\le K$
let $C_j$ consist of residues $t$ modulo $P$ whose bits at positions
$K,\ldots,m-1$ contain a run of $h_j=L+j$ consecutive zeros. Write
$C_0$ for all residues. These sets are nested unions of aligned
$Q$-blocks and

$$
|C_j|\le Pm2^{-h_j}\le P2^{-j}.
$$

Write $\ell(r)=\max\{j:r\in C_j\}$. Our rule for every arrow is

$$
r\longrightarrow t\quad\Longrightarrow\quad
t\in C_{\min(\ell(r)+1,K)}
$$

where $r,t$ are its source and target residues. Any reciprocal pair
must then stay entirely in $C_K$.

The kernel contains all $B$-periodic binary strings since
$(1+T)^B=1+T^B$ and $B\le d$. Choose any linear complement of this
subspace. Thus each $z$ is uniquely $X+Y$, with $X$ arbitrary on $B$
positions and repeated, and $Y$ in a space of dimension $d-B$ and
period dividing $P$.

Partition the period of length $P$ into aligned blocks of length $b$.
For each such block $D$ prescribe the largest level
$j(D)=\min(\ell(r)+1,K)$ demanded by any $r$ for which $D$ is wholly
inside the cyclic interval $[r+K,r+m-1]$. Use level 1 by default.
Every such interval contains a full block since $m-K\ge2b$. For $j\ge2$
all blocks with level at least $j$ lie in the union of the $Q$-blocks of
$C_{j-1}$ extended to the right by $m$. Therefore

$$
b\,|\{D:j(D)\ge j\}|\le (1+m/Q)|C_{j-1}|,
\qquad \sum_D j(D)=O(P/b).
$$

To enforce the rule it suffices to make the actual word contain a
zero run of length $h_{j(D)}$ inside every occurrence of $D$.
The bits of that run appear in the required positions of the output
residue for any demanding source.

Each block of $X$ is used in two blocks $D$ a distance $B$ apart, and
each of these sees at most four possible particular patterns.
Divide the block of $X$ into eight equal slots. Assign one slot to each
combination of a copy and a particular pattern, padding unused patterns
arbitrarily. For any fixed $Y$, a uniformly random slot XORed with the
fixed contribution from $Y$ and the pattern is uniform. The slots
can be constrained independently.

A slot of length $b/8$ has probability at least $c b2^{-h_j}$ of
containing a run of $h_j$ zeros, for an absolute $c>0$. Indeed the
expected count $\lambda$ of substrings consisting of a one followed
by $h_j$ zeros is $(b/8-h_j)2^{-h_j-1}$. Overlapping occurrences are
incompatible and disjoint occurrences independent, so the probability
is at least $\lambda-\lambda^2/2$. Here $h_j=O(\log m)=o(b)$ and
$\lambda<1$. The loss in log count per slot is thus at most $j+O(1)$.
Across all blocks the loss is $O(P/b)=O(P/m)$.

## Fixing the terminal set simultaneously

Before counting the slots above, mark every block of $X$ used by a
cyclic interval $[r,r+m-1]$ for $r\in C_K$, reducing the interval
modulo $B$. The number of marked bit positions is at most
$(1+(m+2b)/Q)|C_K|=O(P/m^3)$, by the aligned $Q$-block description.
Impose that $Y$ be zero on both copies of all marked blocks. These
homogeneous constraints cost at most twice that many dimensions.
All remaining $Y$ choices can now use a **common** assignment on
the marked blocks of $X$.

On those marked blocks force the first $h_K$ positions of each of the
eight slots to give zeros in its assigned pattern. Leave the other
marked bits temporarily independent and fair. Every length-$m$ interval
in these blocks has at most $O(\log m)$ fixed bits, because it meets
a bounded number of blocks and each has only $8h_K$ fixed bits.

For each unordered residue pair $r,t\in C_K$, including $r=t$, forbid
both $r\to t$ and $t\to r$ occurring together for any of the possible
particular patterns. Each target residue fixes a prescribed length-$m$
block of $X$ up to at most 16 choices, since the low output window
meets at most two aligned $P$-blocks. Taking a union over all
$16^2$ choices for both directions only costs a constant factor. The two intervals of $X$ start
at $r,t$ modulo $B$. If they are disjoint, the bad event has probability
at most $P^{-2+o(1)}$. If they meet, using just the first interval
gives at most $P^{-1+o(1)}$.

Join events if any of their intervals intersect modulo $B$. For each
event at most $O(mP)$ neighbors have disjoint internal intervals and
at most $O(m^2)$ neighbors have overlapping internal intervals. Indeed
one starting residue must be within $m$ of one of two given starts
modulo $B$, and for overlapping intervals the second start is also
within $m$ of the first. Each residue modulo $B$ has only two lifts.
The total neighboring probability is $o(1)$. The asymmetric local
lemma with weights twice the event probabilities now avoids every
bad event. Explicitly, the product of one minus the neighboring weights
is at least one minus their sum, hence at least $1/2$. Nonneighbors
use disjoint independent variables, giving the usual conditional
probability induction. Zero-probability events can be dropped.

Fix one successful assignment of all marked blocks. No reciprocal
arrows are possible inside $C_K$, and the strict increase of level
outside it excludes the rest. The unmarked slots still admit the
count above independently for each remaining $Y$. By uniqueness of
$X+Y$ we obtain

$$
\log_2 a_d\ge (d-B)-O(P/m^3)+B-O(P/m^3)-O(P/m)
=d-O(d/\log d).
$$

The small-order thresholds implicit in this proof are large. The
asymptotic statement gives the order of the logarithmic deficit and
does not estimate the optimum accurately at the orders of the
computational checks.

## Exact minimum sizes at small orders

The standalone program `pascal.c` uses the complement of the seed graph
after removing every looped vertex. An eligible seed is one of its
remaining vertices. A clique is precisely a simultaneous omission set.
The example emitted by the program lists omitted seeds as decimal
integers encoding the first $d$ bits of each omitted word. The last
column counts distinct groups of minimum size.

| Order $n$ | Eligible | Maximum omitted | Minimum words | Groups |
|---:|---:|---:|---:|---:|
| 2 | 0 | 0 | 2 | 1 |
| 3 | 1 | 1 | 3 | 1 |
| 4 | 3 | 2 | 6 | 1 |
| 5 | 4 | 2 | 14 | 2 |
| 6 | 5 | 2 | 30 | 2 |
| 7 | 18 | 4 | 60 | 1 |
| 8 | 34 | 4 | 124 | 1 |
| 9 | 80 | 6 | 250 | 3 |
| 10 | 112 | 6 | 506 | 4 |
| 11 | 235 | 8 | 1,016 | 14 |
| 12 | 511 | 11 | 2,037 | 2 |
| 13 | 961 | 20 | 4,076 | 3 |
| 14 | 1,645 | 41 | 8,151 | 3 |
| 15 | 3,421 | 42 | 16,342 | 1 |

The solver recovers an arrow owner from the zero-seed trajectory
and a $P$ by $M$ inverse table of homogeneous states. Indeed the
difference between a seed's word and the zero-seed word is the
homogeneous sequence with the given seed, hence $P$-periodic.
At every phase the low $d$ bits give a permutation of all seeds.
To enumerate cliques, greedily color the candidate vertices and
process them in reverse color order. A prefix with $k$ colors
contributes at most $k$ further vertices to a clique. Prune only
when this bound falls strictly short of the best size already found.
Every maximum clique is counted once by branching on its last member
in that order and recursing on its earlier neighbors.

```sh
cc -std=c17 -O3 -march=native pascal.c -o pascal
./pascal
./pascal -n 14
./pascal -n 15
```

## Transferring the minimum-cover estimate to nonlinear cuts

Write $a_d$ for the maximum omissions from the Pascal cut, $d=n-1$,
$M=2^d$, and $R$ for the block length in the switch construction.
There are at least $2^{\Omega(a_d/(d^3\log d))}$ numbered **nonlinear** cuts
whose maximum omissions all lie in $a_d(1\pm O(1/d))$. Thus even the
number of removable layers, which is already $o(M)$, can stay almost
unchanged while the coloring becomes nonlinear.

**Proof.** Set $E=\lfloor a_d/d^2\rfloor$. The asymptotic estimate
above implies $E$ grows faster than any power of $d$. Among the
$M/2$ middle addresses partition the line into intervals of length
$E$ with a possible shorter last interval. The freely switchable
aligned set from Section 12 has $\Omega(M/(d\log d))$ addresses.
In the short-period case require $a+3$ initial zeros instead of $a+1$
so that all addresses are multiples of $2R$. This costs a constant
factor and still gives identity on each unmodified group of length
$4R$. Some interval contains at least $\Omega(E/(d\log d))$ of
the aligned addresses by averaging. Take any nonempty even subset $J$
of those addresses. This gives the claimed number of distinct nonlinear
cuts. They support all crossing arrows by the switch construction.

Let $S$ contain all source positions in the consecutive groups of
length $4R$ from the first modified group through the last one in the
first half, and include the corresponding interval in the second half.
Then $|S|=O(E+R)=O(E)$, since the affected groups start at $2t$ and
$2t+M$ with $t\in J$. Outside $S$ the state at a group start is
the original seed $s$, since the involution $V$ acts an even number
of times in each interval. Inside $S$ the group starts in either
$s$ or $V(s)$.

For all source positions together the switched proposals
$s\mapsto W_i(s)$ use at most $256R$ different functions. Indeed each
is specified by the group start choice, the four high-bit forcing
values, whether this group receives the forcing flip, and its position
among $4R$ steps. The table is fixed throughout. Every such function
is injective since each step permutes the states and the proposal
retains the input state as its low bits. The same bound holds for the
original Pascal cut. Remove from consideration all seeds that ever
propose a label in $S$ under either coloring. This removes $O(RE)$
seeds.

Also exclude the endpoints of every feedback transposition
$\mathcal E_{i,h}(t)$ for $t\in J$, at most $4R|J|$ further seeds.
For any remaining seed all proposals outside $S$ coincide under the
two colorings. In those groups it starts as $s$ and the transpositions
leave it untouched in the coordinates following the Pascal solution.
No remaining proposal points into $S$, so a reciprocal pair among the
remaining seeds can occur only outside $S$. The two seed graphs
therefore agree on the remaining induced subgraph, including its loops.

Deleting $k$ vertices changes the maximum independent set size by at
most $k$ even with loops. Thus the two omission numbers differ by
$O(RE)=O(a_d/d)$, as claimed.

# 15  Necessary conditions for bipartite cuts

Let $n\ge2$. Fix a nonconstant coloring $c$ of the $N=2^n$ positions, put $M=N/2$
and let $A_i$ be the set of windows possible at $i$ among all cyclic
words that stay across the cut. In particular every $x\in A_i$ has
$c_x=1-c_i$. All indices of $c$ are cyclic modulo $N$. A low pair is
$P_t=\{2t,2t+1\}$ and a high pair is $Q_t=\{t,t+M\}$. A mixed pair
has opposite colors at its two vertices. We assume undirected coverage
of the complete bipartite target, so for every crossing pair at least
one of $x\in A_i$ and $i\in A_x$ holds.

## Low-bit permutivity forces high-bit permutivity

**Theorem.** For $n\ge2$, if every low pair is mixed, then every high
pair is mixed too.

Given the low $n-1$ bits of a window at phase $i$, the previous window
must belong to the corresponding low pair. Its required color determines
it uniquely. Iterating backwards all the way around the cyclic word
shows that $A_i$ cannot contain both members of any high pair.

Suppose $Q_t$ is monochromatic. We can take $t$ even, because flipping
the low bit flips both colors. Write $c_t=c_{t+M}=d$. Then
$c_{t+1}=c_{t+1+M}=1-d$. Choose $j\in P_{t+1}$ of color $1-d$.
Neither $t$ nor $t+M$ can point to $j$. For either arrow the successor
would have to belong to $Q_{t+1}$ and have color $d$, which is
impossible. Thus $A_j$ must contain both $t$ and $t+M$, a contradiction.

## When only the high pairs are known to be mixed

**Theorem.** Suppose $c_{i+M}=1-c_i$ everywhere but at least one low
pair is monochromatic. Call $t$ a defect root if $P_t$ is monochromatic,
and write $b_t=c_{2t}=c_{2t+1}$ in that case. Define the binary
difference $s_i=c_i\oplus c_{i-1}$. After possibly exchanging colors,
all the following conditions are necessary.

1. For every root $t$, $c_{2t-1}=1-b_t$ and $b_t=s_t$.
2. Every pair $P_t$, defective or otherwise, contains some label with
   color $s_t$. Every defect root is a transition of the sequence
   $r_i=c_i\oplus c_{i+M/2}$, so $r_t\ne r_{t-1}$.
3. For $n\ge3$ no two roots are consecutive. At a root $t$ the
   block $(c_{4t-1},c_{4t},c_{4t+1},c_{4t+2},c_{4t+3})$
   is either $00110$ or $11001$. Neither $2t$ nor $2t+1$ is a root.

4. For $n\ge3$ every root is even, and roots have cyclic spacing at
   least four. Thus every monochromatic low pair begins at a multiple
   of four. If $n\ge4$, at most $N/8$ of the $N/2$ low pairs are
   monochromatic.

**Proof.** Once the high $n-1$ bits of a window are given,
its successor must be in the corresponding high pair and the required
color determines it uniquely. Iterating forwards around the cycle
shows that $A_i$ cannot contain both members of any low pair. If $P_t$
is monochromatic with color $d$, then $A_{2t}\cup A_{2t+1}$ contains
**every** label of color $1-d$, since each such label can point to at
most one of $2t,2t+1$. If $c_{2t-1}=d$, then neither $2t$ nor $2t+1$
can point to the label in $Q_t$ of color $1-d$. The required preceding
label would have to belong to $P_t$ and have color $1-d$. This proves
$c_{2t-1}=1-d$.

For any root $y$ and any $i$ of color $1-c_y$, the relation
$c_{i-1}=b_y$ rules out $i\to y$ and forces $i\in A_y$. There are
roots with both values of $b_y$, because adding $M/2$ to a root flips
$b_y$. Adding $M$ to a root preserves both $b_y$ and $s_y$ and flips
$c_y$.

Suppose roots with $b_y=0$ and $b_y=1$ could have the same difference
$s_y=e$. Choose representatives $y,z$ respectively modulo $M$ with
$c_y=1-e$ and $c_z=e$. Then $c_{y-1}=1=b_z$ and $c_{z-1}=0=b_y$.
Neither orientation of $\{y,z\}$ would be possible. It follows that
there is one value of $s_y$ for each value of $b_y$, and these two
values differ. Exchanging colors preserves $s_y$ and flips $b_y$, so
normalize to $s_y=b_y$. This proves the first assertion and the
first part of the second. The transition of $r$ follows from
$s_{t+M/2}=1-s_t$ at every root.

To prove the third assertion, fix a root $t$ and a color $d$. Take a label
of color $d$ from each of $P_{2t}$ and $P_{2t+1}$ if both choices are
possible. The two chosen labels must have **different** preceding
colors. Indeed if those preceding colors were both $b$, choose a
root $y$ with $c_y=1-d$ and $b_y=b$. Both chosen labels would be
forced into $A_y$. At phase $y+1$ their successors would have to be
in $Q_{2t}$ and $Q_{2t+1}$, respectively. Their required colors agree
and $c_{2t}=c_{2t+1}$. Therefore those successors belong to the
same low pair. They are distinct, contradicting the restriction on
$A_{y+1}$.

If either child pair is monochromatic, its two preceding colors
are different by the first assertion, so the other pair cannot use
its color at all. Both children are then roots and their colors are
$s_{2t}=1$ and $s_{2t+1}=0$. This gives $1100$ with predecessor zero.
Otherwise write the two mixed pairs as $(a,1-a)$ and $(b,1-b)$.
If $a=b$, their second labels would have both the same color and
the same predecessor color. Hence $b=1-a$. The labels of color $a$
then have preceding colors $c_{4t-1}$ and $1-a$, forcing
$c_{4t-1}=a$. This gives the two remaining cases, as claimed.

It remains to exclude the possibility of consecutive roots when
$n\ge3$. At least one root $t$ has two mixed children $P_{2t}$ and
$P_{2t+1}$. Otherwise the root set would be closed under $t\mapsto2t$
and $t\mapsto 2t+1$, hence would include every residue by repeated
doubling and appending bits. But then $c_{2t-1}=1-c_{2t}$ for each
$t$ and every low pair is monochromatic. The colors would have period
four, contradicting $c_{i+M}=1-c_i$.

Fix such a root $t$, and write $a=c_{4t}$. The labels of $P_{2t}$
are both preceded by color $a$, and those of $P_{2t+1}$ are both
preceded by $1-a$. For any root $y$ put $q=b_y\oplus a$.
At phase $y$ the label of color $1-c_y$ from the mixed pair
$P_{2t+q}$ is forced, since its predecessor color is $b_y$.
Consequently phase $y+1$ must contain a label of $Q_{2t+q}$.

Now suppose $y+1$ is a root too. Of the low pairs $P_t$ and
$P_{t+M/2}$, exactly one has the required color $1-c_{y+1}$. In
this pair, the first label has predecessor color $c_{y+1}$ and
the second has predecessor color $1-c_{y+1}$. Thus the mandatory
choice at phase $y+1$ has low bit
$b_{y+1}\oplus c_{y+1}=c_y$. Since $A_{y+1}$ can use only one
label from this pair, we must have $q=c_y$. But replacing $y$ by
$y+M$ keeps $q$ and flips $c_y$, a contradiction. This excludes
consecutive roots and therefore rules out the $1100$ case above.

For the fourth assertion, a root cannot belong to a monochromatic
low pair by the third assertion. If a root $y$ were odd, then
$s_y=1$. The root $y+M/2$ would also be odd and hence have difference
one, contradicting $s_{y+M/2}=1-s_y$. Therefore all roots are even
and $c_{y+1}=1-c_y$ at every root.

Suppose two roots are at distance two. We can choose such a pair
$y,y+2$ with $c_y=1$ and **either** prescribed value of $b_y$,
using the translates by multiples of $M/2$. For both choices
$c_{y+1}=0$. Fix any root $t$. At phase $y+2$ the mandatory low
bit from the appropriate pair $P_t$ or $P_{t+M/2}$ is
$c_{y+1}=0$, by the same calculation as before.

Let $v$ be the element of $P_{2t+1}$ of color one. There is a
label $x\in P_v$ of color zero. Indeed, if $v$ is a root, it is
even and hence equals $4t+2$ modulo $N$. The five-color block above
gives $s_v=0$, so $b_v=0$. Otherwise $P_v$ is mixed.
Now choose $y$ with $b_y=c_{x-1}$. This forces $x\in A_y$ and
therefore $v\in A_{y+1}$, since that phase requires color one.
It follows that $A_{y+2}$ must use $Q_{2t+1}$, contradicting the
mandatory low bit zero. This proves the spacing claim.

These are restrictions on undirected coverage alone. They require no
prior assumption that both orientations occur. They do not prove
that a coloring with only high-bit permutivity is impossible.

## A restriction on sparse isolated sides

Assume one nonempty side $S$ of a realizable complete bipartite graph
contains no cyclically consecutive labels. Let $M=N/2$. Regard a label
$x$ as the edge $x\bmod M\to\lfloor x/2\rfloor$ of the binary shift
graph on $M$ states. Let $A$ and $B$ be the sets of sources and destinations
of the labels in $S$. No two labels in $S$ have the same destination,
so $|B|=|S|$.

**Proposition.** The states omitted by $B$ form an independent set in
the shift graph, including a prohibition on loops. In particular
$|S|>N/4$.

**Proof.** Write $T$ for the opposite side. Any arrow starting at a
position in $S$ must point to a label in
$D=\{y\in T:y\bmod M\in B,\ \lfloor y/2\rfloor\in A\}$, since its
two neighboring phases belong to $T$ and must read labels in $S$.
Consequently every position $y\in T\setminus D$ must support the
arrows $y\to x$ for **every** $x\in S$.

First suppose $A=B$. Since each state in $B$ has exactly one incoming
label from $S$, the equality of source and destination sets makes
the $S$-edges a permutation of $B$. If $B$ is proper, take a label
$y$ with source outside $B$. Then $y\in T\setminus D$. At phase $y$
all $S$-labels occur across the legal words. This remains true up to
the next phase in $S$, since consecutive phases in $T$ follow the
permutation. At that next phase in $S$, the other outgoing edge at
each state of $B$ must occur. Its destination is also in $B$, since
the following phase is in $T$. Thus $B$ is closed under both possible
successors of each state, which forces $B$ to be the entire shift
graph by shifting in any prescribed state in $n-1$ steps. This
contradicts properness.

Now suppose $A\ne B$. As $|A|\le |B|$, some label in $S$ ends outside
$A$. If $y,y+1\in T$, then $y$ cannot point to that label, so $y\in D$.
For any $u\notin B$, the labels $2u,2u+1$ belong to $T$, giving
$2u\in D$ and hence $u\in A$. This proves $A\cup B$ is the whole
state space. If $B$ is already the whole state set the assertion
is immediate. Otherwise $A\setminus B$ is nonempty,
so a label of $S$ starts outside $B$. The same argument in reverse
shows $y+1\in D$ whenever $y,y+1\in T$. Therefore both labels $2u$
and $2u+1$ have sources in $B$ for every $u\notin B$. This is precisely
the independence assertion.

The shift graph has indegree and outdegree two. All incoming edges
of the omitted states come from $B$, so there are at most $M/2$
omitted states. Equality would require every outgoing edge from $B$
to go to the omitted set, contradicted by the loop at state zero.
Hence $|S|=|B|>M/2$. 

One can sharpen the support description. In the case $|S|<M$ we
proved that $A\cup B$ is the whole state set and $T\setminus D$
contains only positions isolated within $T$. Since $B$ is proper, we
have $|A|<M$ and $B\setminus A\ne\varnothing$. Each state in
$B\setminus A$ has exactly one incoming label in $T$, necessarily
in $T\setminus D$. Thus at least one such full-support position $y$
exists. For each $a\in A$, select an $S$-label of source $a$ and
realize it at $y$. Its predecessor is a label in $D$ ending at $a$,
because $y-1\in S$. Each state of $A\cap B$ therefore has its
unique incoming $T$-label in $D$. Each state of $A\setminus B$ has
both incoming labels in $D$ by the consecutive-pair argument above.
Hence **the forced full-support positions outside $D$ are exactly
the unique incoming $T$-labels of states in $B\setminus A$**.

**A numerical strengthening.** Take $d=n-1$ and let $L$ be the
smallest odd integer at least $d$. For every cyclic binary word of
length $L$, its consecutive $d$-bit windows follow the shift graph.
At most $(L-1)/2$ of these windows lie outside $B$ by independence.
Averaging over the uniform word makes every window uniform on the
$M$ states. Thus

$$
 |S|\ \ge\ \frac{N}{4}\left(1+\frac{1}{L}\right).
$$

If desired, partition all $L$-bit words into their rotation orbits,
of which there are $C_L$. The window starting at zero visits each state
$2^{L-d}$ times across all words. Each orbit has odd size and can use
at most half its size rounded down outside $B$. This gives the slightly
stronger $|S|\ge M/2+C_L/(2\cdot2^{L-d})$. In particular, at
$N=128$ we have $L=7$ and $C_L=2+(128-2)/7=20$, so a nonempty
side with no consecutive labels needs at least 37 vertices.

# 16  The order-13 example in an infinite family

The two changes at order 13 can be specified by placing two windows
of related affine trajectories. This gives a rule that survives changes
in order. The reason for the failure of directed coverage is a product
of two intersecting transpositions. The reason undirected coverage
survives is a separate constraint on the labels visited by the moving
seeds.

**Theorem.** Let $r$ tend to infinity through powers of two and put

$$
P=2^r,\qquad Q=P/2,\qquad d=Q+r,\qquad n=d+1,\qquad N=2^n.
$$

At every sufficiently large such order, **two** changes to the Pascal
table suffice to cover $K_{N/2,N/2}$ with exactly three nonclosing
seeds. The one-lap permutation has a single 3-cycle off its fixed set.
Precisely $3N$ crossing arrows are impossible.

More generally there is an integer $M_*$ with

$$
M_*\ \ge\ 2^{Q-O(Q\log r/r)}=N^{1-o(1)}
$$

such that for each positive **odd** $m\le M_*$ we can make $2m$ changes
and obtain $m$ disjoint 3-cycles, no other moving seeds, and full
undirected coverage. Then $3mN$ crossing arrows are impossible. The
number of moving seeds is unbounded, though the displayed lower bound
does not guarantee a positive fraction of the seeds.

The same placement rule works at $r=4,8,16$, giving window widths
13, 137 and 32,785. These finite members have separate certificates.
The proof for large $r$ is an existence argument. We make no assertion
that the finite checks reach its threshold. In particular this is a
family of numbered cuts, with a specific order-13 member. A procedure
for extending an arbitrary order-13 cut is a different question.

## The construction

Use the seed convention of Section 5. All vector additions in this
section are over the binary field. For a bit sequence $w$, let $V_a(w)$
denote its $d$ consecutive bits starting at $a$, low bit first.
The odd entries of Pascal row $d$ are at $0,r,Q,d$. In an aligned
block of $P$ phases, the unchanged affine recurrence reads

$$
w_l+w_{l+r}+w_{l+Q}+w_{l+d}=1+h+l_0.
$$

Here $l_0$ is the low bit of the relative phase. The constant $h$ is
the XOR of the absolute position bits $r,Q,d$. In four aligned blocks
it follows the pattern $b,1+b,b,1+b$, with $b$ the XOR of bits $Q,d$.
These patterns complement half a lap later. We take $r\ge4$.

Write $B_{a,h}(x)$ for the state at phase $a$ from seed $x$ under this
affine recurrence, and $A$ for the homogeneous step. All affine
trajectories have period dividing $P$. Indeed with $D=1+T$ the left
side is $D^d w$, and the right side is a combination of $E_0,E_1$.
Both have periodic lifts as $d+1<P$. Also $A^P=I$.
Let $e_0$ be the lowest unit vector and set
$$
v_a=A^{-a}e_0,\qquad \sigma_a=\sum_{l=0}^{a-1}v_l .
$$
Changing $h$ changes the pulled-back seed of a fixed state by
$\sigma_a$. Subscripts on $v,\sigma$ are cyclic modulo $P$, since
$\sigma_P=0$.

Choose
$$
i=Q/4,\qquad j=Q-3(r-4),\qquad i<p<j,\qquad
p\text{ even},\qquad \Delta=v_p+v_{p+1}.
$$
From a seed $x$ take the two table addresses
$$
t=\lfloor B_{j,1}(x)/2\rfloor,\qquad
u=\lfloor B_{i,0}(x+\Delta)/2\rfloor.
$$
We will require
$$
\begin{aligned}
 2t&\equiv P+p\pmod{4P}, & (2t)_Q&=0,\\
 2u&\equiv 3P+p\pmod{4P}, & (2u)_Q&=1 .
\end{aligned}
$$
In a collection of pairs, all use the same $p$, all addresses must be
distinct, and every $t$ must be smaller than every $u$. Flip precisely
those entries. No further changes will be needed.

## Following the exchanges

For each address $c$, phase $a$ and forcing $h$ there is a swap of the
two seeds $B_{a,h}^{-1}(2c),B_{a,h}^{-1}(2c+1)$, as in Section 11.
Retain two copies of that edge, the original and its translate by
$\Delta$. The subscript 0 or 1 below denotes this translation choice.
The word *contact* means that two distinct edges have an endpoint in
common. Coincident copies of the same swap commute.

For each pair call the swap at $(i,0,u)$ $R$, and that at $(j,1,t)$
$S$. By construction the endpoints are
$$
R_1=\{x,x+v_i\},\qquad S_0=\{x,x+v_j\}.
$$
Thus $R_1,S_0$ meet at $x$, and $R_0,S_1$ meet at $x+\Delta$.
For the moment suppose these are the only contacts, the four indicated
edges each occur just once in the list of tagged swaps, and the triples
for all pairs and translates are disjoint. We prove that these
conditions suffice for the claimed permutation.

A changed address also changes the external forcing twice in each
half-lap. In coordinates following the affine solution a forcing flip
at $a$ adds $v_a$. This translation commutes with the swaps of its
own phase, whose edges have that same direction. Place the addition
for $p$ after its swaps and that for $p+1$ before its swaps.
Together they insert $\Delta$ between the phases. At an intermediate
state before the second addition the physical coordinate differs by
one low bit from the coordinate after it. Equivalently one can use
the coordinate before **either** addition for the low $r$ bits at
$p+1$, since $A^{p+1}v_p=Ae_0$ changes only the highest state bit.

Without external changes, all untranslated swaps commute and each
appears an even number of times in a group of four blocks. Such a
group is the identity. With one pair of forcing changes it is the
conjugate of translation by $\Delta$ by the preceding part of the
group, hence an involution. There is at most one pulse pair per group.
The $m$ groups containing the first addresses all have the same
action. So do the $m$ containing the second addresses. The second
half repeats this with complemented $b$. For odd $m$ each run
therefore reduces to one group.

Move the four translations to the end of the product, where they
cancel, tagging the intervening exchanges according to the accumulated
translation. Isolated exchanges cancel. Indeed, for any fixed phase
the number of blocks between changes of translation status in a half-lap
is even, since the two pulse blocks have indices 1 and 3 modulo four.
Both status classes thus have even size in that half. Each block
gets the opposite forcing at the same status in the second half.
Each isolated tagged exchange therefore occurs an even number of times.

For each pair the following list gives the remaining swaps in
chronological order. Each block supplies $R$ if $h=0$ and $S$ if
$h=1$. The translation changes after $R$ or before $S$ in the pulse
block since $i<p<j$.

| Group | $b$ | Pulse block from zero | Exchanges |
|:---|---:|---:|:---|
| First half, $t$ | 0 | 1 | $R_0 S_1 R_1 S_1$ |
| First half, $u$ | 1 | 3 | $S_1 R_1 S_1 R_1$ |
| Second half, $t$ | 1 | 1 | $S_0 R_0 S_1 R_1$ |
| Second half, $u$ | 0 | 3 | $R_1 S_1 R_1 S_0$ |

Restricting to $R_0,S_1$ gives $R_0 S_1^4 R_0 S_1^2=I$.
On $R_1,S_0$ the product reduces to $R_1 S_0 R_1 S_0$. Thus the
actual return cycle is
$$
x\longrightarrow x+v_j\longrightarrow x+v_i\longrightarrow x .
$$
At every phase, in affine seed coordinates, trajectories from this
triple stay in its union with its translate by $\Delta$, subject to
the intermediate-bit observation above. This holds even in groups
that were canceled in the product, since each individual swap preserves
this union and the inserted translation exchanges the two triples.

## Which additional contacts must be avoided?

We now work at sufficiently large $r$, with even $3Q/8\le p<Q/2$.
There is a useful linear projection $\pi$ from the $d$-bit seed
space to $Q$ bits under which $v_a$ maps to the coordinate vector
$e_{a\bmod Q}$. To see this, $e_0,Ae_0,\ldots,A^{d-1}e_0$ form a
basis by their successive leading positions, and the same is true
of the inverse powers by multiplying through by $A^{d-1}$. The
annihilating polynomial of $A^{-1}$ is $(1+z)^d$, divisible by
$1+z^Q$. Reducing modulo the latter gives exactly this projection.

For one fixed pair, parameterize the phase of a $t$ exchange as $j+s$
and that of a $u$ exchange as $i+s$. Write $Y_s$ for the state at
phase $-s$ of the trajectory from $x$ with forcing choice 1.
The endpoints of the translated and untranslated exchanges are
$$
\begin{aligned}
t:\ &Y_s+\eta\sigma_{j+s}+\epsilon\Delta+e v_{j+s},\\
u:\ &Y_s+\sigma_s+A^{-s}\Delta+\eta'\sigma_{i+s}
                  +\epsilon'\Delta+e'v_{i+s}.
\end{aligned}
$$
Here $\eta=h+1+s_0$, $\eta'=h'+s_0$, and $e,e'$ independently take
both bit values. These formulas follow by shifting the two defining
trajectories back $s$ steps. The forcing parity shifts by $s_0$.
The two original trajectories have opposite forcings, so their
difference at $-s$ is $A^{-s}\Delta+\sigma_s$.

**Equal offsets.** For a contact between the two lines at the same $s$,
cancel $Y_s$, project by $\pi$, and take cyclic first differences
on the $Q$ coordinates, sending $e_l$ to $e_l+e_{l+1}$. This sends
$\pi(\sigma_a)$ to $e_0+e_a$ with indices read modulo $Q$. The term
$A^{-s}\Delta$ contributes $e_{p+s}+e_{p+s+2}$. These two positions
are far from $s,s+i,s+j$ and their successors, since $p$ is far
from $0,i,j$ modulo $Q$. They can only cancel against positions in
$\{0,p,p+2\}$. The only pair at distance two there is $p,p+2$.
Hence $s=0$ modulo $Q$ and $\epsilon\ne\epsilon'$. Positions $i+1,j+1$
now force $e=e'=0$, then positions $i,j$ force $\eta=\eta'=0$.
The original projected equation requires $\pi(\sigma_s)=0$, excluding
$s=Q$. These are exactly the two intended contacts. Within either
line for fixed $s$ the direction is fixed, so intersecting edges
coincide. At the two anchor phases $i,j$ there are no duplicate copies,
since $\pi(\sigma_a)$ has a run of $a$ ones there and cannot cancel
a sum of at most three coordinate vectors.

**Offsets differing by $Q$.** The projection of $Y_s+Y_{s+Q}$ is an
alternating binary vector. Indeed the homogeneous shift by $Q$ projects
to the identity, and pulling back the intervening $Q$ affine steps
adds alternating coefficients of the $Q$ consecutive directions.
Every other projected term above has only a bounded number of cyclic
changes. Their sum cannot cancel $Q$ changes for large $Q$.

**All other offsets.** For fixed choices of indices and bits the equality
of two endpoints is an affine equation in $x$ with linear part
$A^{-s}+A^{-s'}$. Its kernel dimension is at most $Q/2$. In fact a
fixed homogeneous state for a shift of $s-s'$ has period dividing
$\gcd(P,s-s')\le Q/2$, and the first period determines it. There are
$O(P^2)$ equations. We can discard every bad seed for a single pair
at a cost of at most $O(P^2)2^{Q/2}$ seeds.

For fixed $p$, each individual endpoint in the two lines is an
invertible affine function of $x$. A retained seed can thus exclude
only $O(P^2)$ other seeds by cross-pair coincidences. This last test
also excludes equal addresses, as their phase-zero edges would
coincide. It remains to produce many seeds on which we can afford
these exclusions, without losing undirected coverage.

## Assigning the address bits

Choose a cyclic $Q$-bit word $Z$ and an $r$-bit correction $L$.
Take $x$ to have first $Q$ bits $Z$, then the first $r$ bits of $Z$
XOR $L$. The affine stream from it at phase $0\le l<P$ is
$$
Z_{l\bmod Q}+[l\ge Q]L_{l\bmod r}+F_h(l),\qquad
F_h(l)=[l\ge Q]\,[l\mathbin{\&}r\ne0](1+h+l_0).
$$
Indeed, the sum of the two halves changes by $1+h+l_0$ when
advanced by $r$. This verifies the recurrence and the initial state.
The homogeneous trajectory from $v_a$ is one exactly at $a$ and at
$a+Q+r,a+Q+2r,\ldots,a+2Q-r$ modulo $P$. For $a=0$ this follows
from the same formula with $Z$ supported at zero, $L$ supported at
zero and no forcing. The inverse power shifts these positions by $a$.
In particular, every $r$ consecutive bits contain at most one such
one.

Take an even common $p$ in $[3Q/8,Q/2)$. At positions $i+1,\ldots,i+r+1$
and $j+1,\ldots,j+r+1$, prescribe bits 1 through $r+1$ of $3P+p$
and $P+p$, respectively. Both intervals lie strictly in the first
$Q$ positions for large $r$. In the first interval also XOR the
homogeneous stream from $\Delta$ to compensate for the changed seed.
The resulting bits impose the required two congruences. This last
correction changes at most four positions.

We want the highest bit of $B_{i,0}(x+\Delta)$ to be one and that of
$B_{j,1}(x)$ to be zero. Their positions in the streams are
$i+Q+r-1$ and $j+Q+r-1$. Use $L$ at residues $i-1,j-1$ modulo $r$
to achieve this and set all other bits of $L$ to zero. These residues
are $r-1$ and 11 for large $r$. Finally set $Z_i,Z_j$ to give the
required bits at $i+Q,j+Q$. These two positions had been left free,
and neither affects the two highest bits. Thus every first address
precedes every second address, even across different choices of $Z$.

For the next argument use the uncorrected $Z$, with the two
prescriptions but before the sparse changes just described. At each
phase $a$ modulo $P$ every possible low-$r$ target from the two
triples is a cyclic $r$-window of this $Z$ starting at $a$ modulo
$Q$, XOR the corresponding window of one of $F_0,F_1$, up to at
most $E=12$ bit errors. Indeed the anchor corrections and the two
choices of $Z_i,Z_j$ cost at most six, $L$ at most two, and
$\Delta$ and either $v_i$ or $v_j$ together at most three. The
intermediate pulse position was accounted for above. We will permit
**all** these errors. This removes any dependence on the eventual
choice of $p$ from the list of error patterns.

If there are no opposite arrows in this larger relation on residues,
including no self-arrows, then there are no opposite proposals on the
actual labels. This sufficient condition allows us to choose all the
seeds simultaneously.

## Choosing many seeds that work together

We give a single simultaneous construction. Its purpose is stronger
than eliminating reciprocal arrows separately for each seed. We want
to choose many different seeds whose candidate arrows avoid reversals
even when the two arrows come from **different** seeds.

Use the $Q$-bit word $Z$ before the bounded anchor corrections. In the
two anchor windows at $i+1$ and $j+1$, overwrite the prescribed low
digits with the same digits of $p$ and the specified control bits,
postponing the sparse corrections to the error masks. An even $p$
between $3Q/8$ and $Q/2-2$ has $r-5$ free consecutive digits. Thus
apart from a bounded number of control positions the circular word
has four tracks of independent symbols. There are two long ordinary
tracks and two copies of the same $r-5$ independent marker digits.
Independent symbols mean independent fair bits before any further
restrictions. The $Q$-bit word is used twice over the $P$ phases.

Treat the uncorrected $Z_i,Z_j$ as fixed zeros as well. Both
positions will be overwritten.

Set $b=\lfloor r/16\rfloor$ and $h=\lceil 5\log_2 r\rceil$. Partition
each independent track from its beginning into consecutive slots of
length $b$, leaving a shorter terminal piece unused. Use the same
partition in the two copies of the marker. Every circular $r$-window
contains a whole slot, for sufficiently large $r$. Indeed, it meets
at most one marker region, hence splits into at most three track
segments and a bounded number of control positions. The longest
segment has length at least $2b$.

The fixed templates here are restrictions of a bounded list of
global phase patterns. For each slot, for each of its physical
occurrences (at most four), and for each template, reserve $E+1$
disjoint stretches of $h$ consecutive positions. Fix their bits to
match that template there. All reservations within the same
independent slot are disjoint, possible since $O(h)=o(b)$. The
total number of bits fixed this way is $O(Q\log r/r)$, with only
$O(\log r)$ in any $r$-window since a window meets boundedly many
slots. Every candidate output now contains a run of $h$ zeros, even
after all allowed errors, because it contains an entire slot.
Let $C$ denote the set of residues modulo $P=2^r$ containing such a
run in their low $r$ bits. Then

$$
 |C|\le Pr2^{-h}\le P/r^4.
$$

A reciprocal pair must therefore have both residues in $C$. Mark
all symbols used by the windows starting at these residues, together
with all marker digits. This adds at most $O(P/r^3+r)$ symbols.
We next fix them **once for all seeds**.

For each unordered pair $a,b'\in C$, including equality, forbid the
event that $b'$ is a candidate output at $a$ and $a$ is a candidate
output at $b'$. Over the still random marked symbols each window
uses at least $r-O(\log r)$ distinct independent bits. In particular
one window cannot see both copies of a marker. A prescribed target
requires one of at most $O(r^E)$ length-$r$ strings, allowing the
bounded list of templates and all errors. The probability of a bad
event is at most $P^{-2+o(1)}$ for windows with disjoint sets of
random symbols and $P^{-1+o(1)}$ for windows with a common symbol.
The latter estimate uses just one of the two targets.

Every window shares symbols with $O(r)$ other windows. Ordinary
positions must be within $r$ modulo $Q$, and occurrences of marker
digits lie in a bounded number of intervals of length $O(r)$.
Join events when they use common random symbols. Each event then
has $O(rP)$ neighbors of the first type and $O(r^2)$ of the second.
The sum of their probabilities is $o(1)$. The asymmetric local
lemma with weights twice the probabilities gives a choice avoiding
all bad events, since the product of one minus the neighboring
weights is at least one minus their sum, hence at least $1/2$.
Nonneighbors depend on disjoint random symbols.

Fix any such choice, including the common $p$. All remaining free
bits can be assigned arbitrarily and independently for different
seeds. The union of their candidate residue arrows has no reciprocal
pair, so the actual arrows cannot contain one either. There are

$$
2^{Q-O(Q\log r/r)}
$$

choices of $Z$, since the initial marker restrictions cost $O(r)$
bits. They give distinct seeds, as the remaining free bits occur
unchanged outside the anchors.

The rank exclusions for endpoints of the same seed discard at most
$2^{Q/2+O(r)}$ candidates, even when bounded sparse corrections are
allowed by a union bound. For a fixed retained seed, equality of an
endpoint with one belonging to a second seed leaves only $O(P^2)$
possibilities for that seed. There are $O(P)$ endpoints on each
side, and for fixed phase data the expression in the second seed is
an invertible affine transformation, since $p$ is now fixed.
Greedy deletion therefore retains
$2^{Q-O(Q\log r/r)}=N^{1-o(1)}$ mutually compatible seeds.
Use any odd number of them up to this bound.

This completes the proof. In particular taking one pair gives the
infinite family of double changes. There are also at least
$2^{M_*-1}$ distinct numbered solutions from nonempty odd subsets of
the retained pairs. Exchanging colors cannot identify two of them
because the available addresses all share the prescribed low bits.

## Many changes with exactly the same three moving seeds

There is another way to use spare addresses. Start with one successful
pair at a sufficiently large order in this section. We may freely
add an **even** subset of a set of $\Omega(N/n^3)$ extra addresses
without changing the moving triple or losing undirected coverage.
This gives at least $2^{\Omega(N/n^3)}$ distinct numbered solutions
having just three moving seeds.

Indeed, take the pool of addresses $c$ with the same low congruence
and high bit as $t$, and highest address bit zero. This last condition
puts every additional first address before $u$ by the choice of its
highest bit. The pool has size $\Omega(N/P)$. Parametrize $c$ by a
state $y$ with $c=\lfloor y/2\rfloor$. For a single address the
two endpoints at phase $a$ are affine functions of $y$ with linear
part $A^{-a}$, after fixing the low bit, forcing and translation
choices. As above, different offsets apart from $Q$ give at most
$O(P^2)2^{Q/2}$ bad states altogether. Offsets differing by $Q$ are
excluded by the same alternating projection, since the trajectory
through $y$ has alternating forcing. At the same phase, intersecting
exchanges coincide. We may therefore keep all but a vanishing fraction
of the pool.

Exclude all coincidences with the tagged swaps of the original pair.
For any one retained address, there are $O(P)$ endpoints to protect
and $O(P)$ choices of phase, forcing and translation for another
address. Each choice specifies just one middle string at a given
endpoint. Thus $O(P^2)$ further addresses per choice suffice for
exclusion. Greedy selection gives the claimed pool size.

All new exchanges commute with one another and the old ones, including their
translates. An even number of extra addresses keeps the number of
first-type pulse groups odd. Each pure group still cancels. All
first-type pulse groups use the same changed feedback and hence the
same involution as one another. The reduced table of exchanges on
the two triples is unchanged. The six-coordinate residue restriction
continues to apply, proving the assertion.

The count improves by a factor $P$ in the exponent if one counts
conflicts on average. For fixed phase and translation choices, every
shared endpoint comes from a common seed. Allow this seed to range
over all possibilities. Its homogeneous stream has arbitrary first $Q$
bits and an independent $r$-bit difference between the two halves,
as in the formula for $Z,L$. Condition on the latter difference.
The requirement on the low $r$ address bits of both entries prescribes
two length-$r$ substrings of $Z$ up to fixed additive masks, one
starting just after each phase. If the phase distance modulo $Q$ is
$k$ in the shorter direction, at least $r+\min(r,k)$ independent
bits have been prescribed. Each seed determines both addresses.
There are $O(P)$ ordered phase pairs at each distance and only
constantly many choices of forcing and translation. The number of
conflicting address pairs is at most
$$
O(P)2^d\sum_{k=0}^{Q/2}2^{-r-\min(r,k)}=O(2^d).
$$
The average degree in the resulting conflict graph is $O(P)$. Keep
the half of the addresses with smallest degrees and select greedily.
This retains $\Omega(N/P^2)$ addresses.
Taking even subsets gives **at least $2^{\Omega(N/n^2)}$ numbered
solutions with exactly the original three moving seeds**.

## Three explicit members

The parameters below use the same definitions of $i,j,t,u,\Delta$.
The large-order proof only needs $p$ in its restricted interval for
counting. The finite checks use the actual values.

| $r$ | Window width $n$ | $i$ | $p$ | $j$ | Moving seeds |
|---:|---:|---:|---:|---:|---:|
| 4 | 13 | 2 | 4 | 8 | 3 |
| 8 | 137 | 32 | 50 | 116 | 3 |
| 16 | 32,785 | 8,192 | 12,680 | 32,732 | 3 |

At order 13, $x=1504$ gives **exactly** $t=10,u=1210$, with
$\Delta=51,v_i=4,v_j=272$. It yields the cycle in Section 10.
There are extra contacts at this small order, so the isolated-contact
hypothesis is unnecessary for this member and is not assumed there.
The first-principles check of Section 10 and the independent compressed
check establish both the return map and coverage.

We can also explain the extra contacts. Enumerating the $16P=256$
tagged endpoints gives four additional paths of two edges, centered
at $0,1920$ and their translates by $51$. All come from address 10.
At center zero the two $(a,h)$ tags are $(10,0),(11,1)$. At 1920
they are $(10,1),(11,0)$. Both phases follow the pulse, so they
have the same translation status within any one block. Each active
path receives exactly one swap per block of its status. In the first
half there are $(2u-2t)/P=150$ translated blocks and 106 untranslated
blocks at these phases. In the second half the status repeats and the
forcing reverses. Each first-half product has even length, so it
reduces to a power of the product of the two swaps. Interchanging
them gives the inverse power. The four paths therefore cancel.
The same two contacts as in the general construction account for the
surviving cycle.

At order 137 take $x$ and the resulting addresses in this order.

```
0xb05323270e269e0d37f2a74f3f52e6b438
0x0d582c3020b17dfe817b6dbb8374b58299
0x5bc7b734d829919387134f069bf955a199
```

At order 32,785 the seed, which itself occupies 32,784 bits, is stored
as the second integer of `results/family32785.txt`. The first is $p$.
The generator `residues.c` uses local changes of the free bits until
there are no reciprocal residue arrows. The verifier is independent
of this heuristic.

**Finite certificates.** At orders 137 and 32,785, count distinct
endpoints of the tagged exchanges after reducing each integer modulo
$2^{61}-1$. There are $16P$ entries before merging. We know of 18
repetitions in the actual vectors. The two intended contacts account
for two. At each of phases zero and $P-1$, the two forcings give
the same edge since $\sigma_0=0$ and $\sigma_{P-1}=v_{P-1}$. These
give 16 more, counting two addresses, two endpoints, both translates
and both phases. All 18 identifications concern distinct pairs of
entries. The counts after reduction are 4,078 and 1,048,558,
respectively, both exactly $16P-18$. A projection can only decrease
the distinct count. Therefore there are no further contacts, with
no probabilistic assumption about the modulus.

At order 137 the algorithm of Section 13 checks the full list of
missing pairs, which is empty. At order 32,785 the verifier instead
follows the six possible seed coordinates under both affine forcings
over one block. It records 296,588 distinct arrows between the 65,536
residues and checks there is no reciprocal pair, including self-arrows.
This uses the actual six coordinates, which give a smaller sufficient
test than the enlarged error sets used for the existence proof.

```sh
make residues
./residues | cmp - results/family32785.txt
python3 -B family.py
```

# 17  A commutator with four changes

**Theorem.** For every sufficiently large power of two $p$, put
$d=3p$, $n=d+1$, $N=2^n$. There are at least
$2^{3d-O(\log d)}$ distinct normalized cuts obtained by changing
four entries of the Pascal middle table for which the one-lap permutation
moves exactly three seeds and every unordered crossing pair is covered.
Thus even the smallest possible nonzero number of moving seeds can
coexist with undirected coverage in arbitrarily high orders.

The construction uses a commutator of two matchings. The one exceptional
intersection makes a three-cycle. A separate local argument ensures that
the three moving seeds never propose opposite arrows.

## Periodic coordinates

Write $P=4p$, $m=\log_2 P$. The Pascal mask uses just the four bits
$0,p,2p,3p$. A pure block of $2P$ positions has fixed high contribution
$h$, so its original affine forcing is $1\oplus h\oplus (a\bmod2)$
at relative position $a$. The unmodified recurrence therefore runs on a
$P$-periodic string $X$ with the column parities

$$
X_t\oplus X_{t+p}\oplus X_{t+2p}\oplus X_{t+3p}
=1\oplus h\oplus(t\bmod2),\qquad 0\le t<p.
$$

Indeed the first $d$ bits determine the remaining $p$, and the periodic
extension satisfies the recurrence. Let $\pi$ denote projection to the
first $d$ bits. For each fixed parity vector this projection is bijective.
Use cyclic indices modulo $P$ on strings, with rotation
$(\rho_l X)_{a+l}=X_a$. Write $e_a$ for a unit vector, and put

$$
D_a=e_a+e_{a-p},\quad
E_a=\mathbf1_{[a-p,a)},\quad Z_a=E_a+E_0,\quad
\delta_a=D_a+D_{a+1}.
$$

All string additions are binary. $E_a$ toggles every column parity.
The vectors $D_a,Z_a,\delta_a$ have zero column parities, so equality
between their sums can be tested after projection without loss.

An address $v$ is a string of $d-1$ bits. At phase $a$, exactly two
affine trajectories have $v$ in positions $a+1,\ldots,a+d-1$. Their
difference is $D_a$. Changing feedback at $v$ exchanges these two seeds
just before the affine step, in the coordinates following the affine
trajectory. Call this exchange $F(v,a,h)$. If $v$ was read at phase $c$
of a reference string $W$ with $h=0$, its two endpoints at $a=c+l$
are precisely

$$
\pi\big(\rho_l W+\gamma E_a+bD_a\big),\qquad
\gamma=h\oplus(l\bmod2),\qquad b\in\{0,1\}.
$$

The rotation changes the required parity by $l\bmod2$. The correction
$E_a$ leaves the middle string unchanged, as does $D_a$.

## Four addresses

Choose

$$
i=\lfloor p/6\rfloor,\qquad r=p/4,\qquad
j=\lfloor p/3\rfloor,\qquad s=p/2,\qquad
\Delta=\delta_r+\delta_s.
$$

Take a random string $X$ with the prescribed column parities for $h=0$.
Let $T$ be the middle string read at $i$ in $X$, and $U$ the middle
string at $j$ in $Y=X+\Delta$. Use two additional independent random
strings with the same parities to obtain $T'$ at $i$ and $U'$ at $j$.
For each address $v$ define
$H(v)=v_{p-1}\oplus v_{2p-1}$. Impose the following conditions on these
four strings, interpreting an address as an integer, low bit first.

| Address | Residue modulo $P$ | Two most significant bits | $H(v)$ |
|:---|---:|:---:|---:|
| $T$  | $r/2$ | 00 | 0 |
| $T'$ | $r/2$ | 01 | 1 |
| $U$  | $s/2$ | 10 | 0 |
| $U'$ | $s/2$ | 11 | 1 |

The constraints are compatible for large $p$. At either read phase
$c=i,j$, they specify the bits in columns $c+1,\ldots,c+m$, a bit
in each of columns $c-2,c-1$, and the XOR of two bits in column $c$.
These column sets are disjoint between $i$ and $j$. They impose only
$O(m)$ affine constraints in total, preserving independence across
columns. The low prescribed bits of $T,U$ specify exactly the substrings
$X_{i+1},\ldots,X_{i+m}$ and $X_{j+1},\ldots,X_{j+m}$, since
$\Delta$ vanishes there. Each substring contains just one 1.

The changed forcing occurs at $2v,2v+1$ and their translates by $N/2$.
To put all eight pairs in separate blocks, impose the additional
condition that each address lies away from the endpoints of its quarter
by at least $P$. The probability of failure is
$2^{-d+O(m)}$ for each address, by uniformity before conditioning.
The block-relative phases are $r,r,s,s$ and the high bits are
$0,1,0,1$ in the first half, then $1,0,1,0$ in the second.

## Intersections of translated exchanges

Allow each exchange to be translated in seed coordinates by $\pi\tau$,
$\tau\in\{0,\delta_r,\delta_s,\Delta\}$. Compare endpoints by the
formula above.

First discard coincidences between endpoints based on independent
reference strings, or based on distinct rotations $l,l'$ of the same
random string. For each specified comparison of the first kind the
unconditioned collision probability is $2^{-d}$. For the second kind,
the linear map on homogeneous variations is
$\pi(\rho_l+\rho_{l'})$. Its kernel consists of strings of period
dividing $\gcd(P,l-l')\le 2p$, because projection is injective on
zero-parity strings. Its rank is therefore at least $d-2p=p$.
Conditioning on the address constraints costs a factor at most
$2^{O(m)}$. A union bound over $O(P^2)$ comparisons gives probability
$o(1)$ of any such collision. By the same reasoning we can also exclude
all endpoints in

$$
\pi(X+V),\qquad V=\langle D_i,D_j,\delta_r,\delta_s\rangle,
$$

except those from $T,U$ at rotation zero. For these latter two, $h=1$
is excluded as well since $Z_i$ and $Z_j$ have weight of order $p$ and
the other masks have bounded weight.

It remains to examine equal rotations based on the same random string.
For the same address at phase $a$, equality requires

$$
\tau+\tau'+(b+b')D_a+(\gamma+\gamma')Z_a=0.
$$

If the last coefficient is one, $a$ must be within five of zero on
the circle, since $|Z_a|=2\min(p,\operatorname{dist}(a,0))$. Here
distance is circular and bars indicate Hamming weight. The supports
near zero or $-p$ cannot cancel $\delta_r$ or $\delta_s$, so
$\tau=\tau'$. If the last coefficient is zero, the same conclusion
holds since a single $D_a$ has weight two. Thus any meeting at the same
address and phase just gives an identical exchange.

For $T,U$ at phases $a=i+l$, $b'=j+l$, equality requires

$$
\rho_l\Delta+\tau+\tau'+eD_a+fD_{b'}
=\gamma Z_a+\gamma' Z_{b'},\qquad e,f\in\{0,1\}.
$$

The left side has weight at most 20. Both coefficients on the right
cannot be one since $|E_a+E_{b'}|=2(j-i)$. If exactly one is one, $a$
or $b'$ is within ten of zero. The column $r+l$ modulo $p$ is then
within a bounded distance of $p/12$ or $-p/12$. The two bits there
from $\rho_l D_r$ are unmatched. Indeed this column is far from
$0,r,s$ and from $a,b'$ modulo $p$, and also differs from the other
three shifted columns. This is impossible.

When both coefficients vanish, the four columns
$r+l,r+l+1,s+l,s+l+1$ modulo $p$ must all be matched by
$\tau+\tau'$, since they are disjoint from $a,b'$ modulo $p$.
This forces $\tau+\tau'=\Delta$ and $l=0$ modulo $p$. The two
runs of two columns cannot be exchanged by a translation since
$s-r=p/4$. We then need $e=f=0$ and $\rho_l D_r=D_r$, which forces
$l=0$ modulo $P$. Hence $h=0$ for both. Conversely these conditions
give exactly one common endpoint.

## The return permutation

For fixed $h$ the unshifted exchanges at all phases in one $P$-period
are disjoint. They repeat in the second period, so the pure block acts
as the identity even with the changed feedback. Let $L_{a,h}$ be the
product of the unshifted exchanges through phase $a$ inclusive, over
all four addresses. This is a matching.

The changed pair of forcing bits at $a,a+1$ is equivalent to conjugating
the translation by 3 on the current state by the phase-$a$ feedback
exchanges. Indeed the changed middle table $g$ gives the input correction
that flips bit 1 and flips bit 0 by $1+g(v)+g(v\oplus1)$, where $v$ is
the current middle address. The Pascal middle function ignores its low
bit for these orders. Thus conjugating by the changed-address exchanges
gives exactly this correction. The two trajectories agree after the
two steps, as in the aligned switch proof. In affine coordinates the
translation by 3 is addition of $\pi\delta_a$ because the two corresponding
positions and their copies one column period earlier must be toggled.
Consequently the modified block acts by

$$
M_{a,h}=L_{a,h}\,\mathrm{Trans}(\pi\delta_a)\,L_{a,h}.
$$

Write $C_a=L_{a,0}L_{a,1}$. The exchanges in these two factors are
disjoint or identical. The translated exchanges by $\pi\delta_a$ are
disjoint from all their unshifted counterparts, since a nontrivial
intersection would require the shift difference $\Delta$. Therefore

$$
P_a=M_{a,0}M_{a,1}=C_a\,C_a^{\delta_a},
$$

where the superscript means translation of both endpoints. In particular
$P_a$ is an involution. Reading the eight special blocks in order,
the whole lap is $P_rP_sP_r^{-1}P_s^{-1}$.

There is just one noncommuting pair of exchanges in these two matchings.
Indeed $i<r<j<s$, so the translated exchange of $T$ at phase $i$ in
$P_r$ meets that of $U$ at phase $j$ in $P_s$, both with $h=0$.
Neither is cancelled by an identical $h=1$ exchange since $Z_i,Z_j$ have
large weight. The reverse placement is excluded by $j>r$. All other
exchanges commute. The commutator of two transpositions sharing exactly
one point is a three-cycle. Its support is

$$
\pi(X+\delta_r+\{0,D_i,D_j\}).
$$

## Prohibiting reciprocal arrows

Follow these three seeds. In any pure block the affine seed coordinates
stay in $\pi(X+V)$. Only the designated exchanges at $i,j$ can touch
this set, and their directions belong to $V$. In a modified block the
two-step input correction preserves this set too by its expression as
exchanges and translation. At the second step of the pair the actual
state may differ from the corrected trajectory in its low bit alone.
The first step uses the original state.

Thus for an input residue $a$ modulo $P$ every possible target residue
is the integer encoded by the cyclic length-$m$ substring of $X$ at $a$,
XORed with one of a bounded list of masks. We may use **all** substrings
at $a$ of $V+\{0,E_0\}$, allowing a further optional flip of the low
bit. In fact $E_0$ accounts for changing $h$, since the initial $d$
bits stay fixed. These masks depend only on $p$ and $a$.

We now choose $X$ so this enlarged directed relation on residues has
no reciprocal pair, including self-pairs. The construction below costs
only a constant factor in probability. An event of probability $o(1)$
can therefore also be excluded, as needed for the previous generic
conditions.

Call a residue near if its length-$m$ substring intersects either of the
two prescribed substrings at $i+1,j+1$ in the full circle of length $P$.
There are $O(m)$ near residues. Each far substring is uniform up to
a bounded factor in point probabilities. For two distinct far starts
whose substrings are disjoint modulo $p$, their joint point probabilities
are $O(P^{-2})$. These claims follow column by column. In all but a bounded
number of columns at most one bit was fixed, leaving any other single
bit fair. The exceptional columns for the leading bits and $H$ conditions
cost only a constant factor.

For each unordered pair of far residues forbid the event of both directed
possibilities, using the enlarged mask lists. The event probability is
$O(P^{-2})$ for substrings disjoint modulo $p$ and $O(P^{-1})$ otherwise.
Join events sharing any column. Each event sees $O(mP)$ neighbors of
the former kind and $O(m^2)$ of the latter. The sum of neighboring
probabilities is $o(1)$, and the total probability sum is $O(m)$ by
this crude estimate. The following refinement makes the total bounded.

For overlapping column intervals at different offsets, prescribe a pair of
target masks and the two exact target residues. If the two substrings are
disjoint on the full circle, each shared column uses two different bits.
They are independent fair bits even after fixing one other bit in that
column, apart from the bounded exceptional columns. The probability is
$O(P^{-2})$. If the circular distance on the full circle is
$0\le k<m$, the union contains $m+k$ distinct bits and its point
probabilities are $O(2^{-m-k})$. Summing over $O(P)$ pairs at each
distance gives a bounded total. With local lemma weights twice the event
probabilities, each neighboring product is at least $1/2$. The conditional
probability induction gives an avoidance probability at least the product
of one minus the weights over all events. This is bounded below by
a positive constant since their sum is bounded and their maximum tends to zero.

For two near residues a substring with at least $m/3$ unfixed positions
has point probabilities $O(2^{-m/3})$. Otherwise more than $2m/3$
positions form a contiguous portion of a prescribed substring containing
at most one 1. In that region $E_0$ vanishes and all other masks have
bounded weight. Such a target cannot be near. Indeed the binary
expansions of $\lfloor p/6\rfloor$ and $\lfloor p/3\rfloor$ alternate
except for a bounded number of leading zeros. Adding an integer of
absolute value at most $m$ changes only the lowest $O(\log m)$ bits,
since a carry or borrow cannot traverse an alternating run.
Every stretch of $2m/3$ bits of a near residue has unbounded weight.
The total probability of any near-near conflict is $o(1)$.

Finally fix one near source $a$. For a far residue $b$ with substring
disjoint from that of $a$ on the full circle, the probability of the
reverse possibility $b\to a$ conditional on the substring at $a$ is
$O(P^{-1})$. A shared column uses different bits, and any two unfixed
bits are independent after fixing at most one other bit, apart from the
bounded exceptional columns. There are only boundedly many proposed
targets $b$ once the substring at $a$ is known. For the $O(m)$ far
residues overlapping $a$ on the full circle use the unconditional
$O(P^{-1})$ bound on the reverse possibility. The total over all near
sources is $O(m^2/P)=o(1)$.

We can therefore meet all conditions at once. No two actual proposals
from moving seeds can be opposite since their residues would be opposite.
This proves undirected coverage, while the three moving seeds exclude
bidirectional coverage. Finally there are $2^{3d-O(m)}$ choices of the
three random strings satisfying all tests, since only $O(m)$ independent
bits have been prescribed and a positive fraction survive. The address
list determines each reference string up to at most two choices, by its
prescribed middle window and column parities. The quarters distinguish
the four entries. Changing the colors globally cannot identify two of
these sparse tables. This proves the claimed count.

## Finite checks

The examples at $p=128,256$ have orders 385 and 769. The program
`quartet.py` generates the four addresses, checks the exact return
permutation and verifies the absence of reversed proposals over a
set of possible states closed under all six ordinary and modified
block types. The search uses the prescribed random seed and a
finite trial budget. Its success at these two values is separate
from the asymptotic proof.

```sh
python3 -B quartet.py -p 128
python3 -B quartet.py -p 256
```

# 18  An explicit family at power-of-two orders

**Theorem.** Take any $m=11+6t$ with integer $t\ge0$, and put $n=2^m$,
$N=2^n$. There is an explicit pair of changes to the Pascal table for
which the return permutation consists of two disjoint 3-cycles and fixed
points. All unordered crossing pairs are covered, although exactly $6N$
directed crossing arrows are impossible.

The construction uses a short periodic template to prevent the moving
seeds from ever proposing opposite arrows. A second sequence, which is
not short-periodic, locates two exceptional interactions in each group
of phases. The proof uses three finite checks on constants. Run
`python3 template.py` to reproduce them. The optional `--blocks`
also verifies the group products at the first order directly.

## Construction and two facts about the template

All bit strings are read low bit first. Let $q$ repeat the 128 bits of

```
0xcecbe43125ecb2721fcd9930008528d5
```

and define $p$ on $0\le r<n$ by

$$
p_r=1\oplus(\nu_2(r+1)\bmod2).
$$

Extend $p$ periodically with period $n$. Let $W$ be the length-$2n$
string with its first $n$ bits equal to $q$ and its last $n$ bits equal
to $q\oplus p$. Put

$$
i=n/8,\qquad j=9n/16.
$$

Change the two addresses $a,b$ read from the length-$(n-2)$ strings
$W_{i+1},\ldots,W_{i+n-2}$ and $W_{j+1},\ldots,W_{j+n-2}$.
Call these address strings $E_s(r)=W_{s+r}$ for $s=i,j$ and
$1\le r\le n-2$. In particular

$$
E_s(r)=q_r\oplus [s+r\ge n]p_{s+r}.
$$

Let $Q,P$ denote the first 128 bits of $q,p$, and $R_u$ denote cyclic
shift by $u$, with output bit $r$ equal to input bit $r+u$.
The following two finite facts are used.

1. For $1\le u<128$, $0\le v<128$ and bits $A,B,C$, the minimum weight of
   $Q\oplus R_uQ\oplus A R_uP\oplus BP\oplus C R_vP$ is 41.
   Every 128 consecutive bits of $p$ agree with the corresponding
   rotation of $P$ except possibly in the slot congruent to 127.
   Thus two starts of the template at different residues cannot
   give identical length-128 strings even after adding the indicated
   masks and allowing up to seven further errors. In a comparison,
   rotate coordinates back to the first template. At most three
   mask exceptions and seven other errors are available against
   distance 41.
2. In each aligned block of 128 positions allow either $Q$ or $Q\oplus P$,
   with arbitrary bits at residues $0,83,85,127$. For each starting
   residue $r$ draw an arrow to every possible seven-bit window value,
   treating successive blocks independently. This gives 358 directed
   arrows on 128 residues. No arrow has its reverse, including loops.

## Address congruences

The two addresses have the same low $m+2$ bits, since $n-j-1>m+2$.
In particular $2a\equiv2b\equiv84\pmod {128}$.
Also $a-b$ is divisible by three, and their popcounts agree modulo
two. We give the modular calculation to justify these last claims
uniformly, with only the base case $m=11$ checked numerically.

Write $L=n/16$ and $r=cL+v$ with $0\le v<L$. For $v<L-1$ the shifted
mask value $p_{s+r}$ is $1\oplus(\nu_2(v+1)\bmod2)$, independent of
$s$. Thus $E_i(r)-E_j(r)$ vanishes except in blocks $7\le c<14$,
where it is $(2q_v-1)p_v$. For the final slot $v=L-1$ in a block,
the relevant value of $p_{s+r}$ is determined by the parity of
$m-4+\nu_2(1+((c+s/L)\bmod16))$. These last-slot contributions
are unchanged when $m$ increases by six. The omitted last slot
$r=n-1$ and first slot $r=0$ are the same exclusions at every order.

Consequently $\sum_{r=1}^{n-2}(-1)^{r-1}(E_i(r)-E_j(r))$ equals a
fixed last-slot contribution plus $7H_L$, where

$$
H_L=\sum_{v=0}^{L-2}(-1)^{v-1}(2q_v-1)p_v,\qquad
H_{2L}=2H_L+(2q_{127}-1)(1\oplus(\log_2 L\bmod2)).
$$

The recursion follows by splitting the longer sum at $L$.
Modulo three, the multiplier over six doublings is one and the three
nonzero additive terms have equal coefficients modulo three. Modulo
two, $H_L$ is the parity of the popcount of $L-1$, by telescoping
the successive popcount parities defining $p$. Hence the sum is
constant modulo six. Its residues modulo three and two give respectively
$a-b$ and the difference of the two popcounts. Both are zero at the
base case, proving the claims. The two addresses differ at
$r=7n/16$ in the strings $E_i,E_j$, since only the latter adds $p_0=1$
at this position.

## Pure blocks and transpositions

Since $n$ is a power of two, the degree $n-1$ Pascal coefficients are
all one. First allow the two changed feedback entries but keep external
forcing unmodified. At an aligned block of length $2n$ this forcing is
$1\oplus h\oplus\operatorname{par}(r)$, where $r$ is the local
phase, $\operatorname{par}$ is popcount parity, and $h$ is the
parity of the block index.

Temporarily use the unchanged feedback as well. The parity of each
window must be the forcing bit. Subtracting two adjacent requirements
over the binary field gives

$$
w_{r+n}=w_r\oplus p_r\qquad(0\le r\le 2n-2).
$$

Here the formula for $p$ is the change in popcount parity from $r$ to
$r+1$. The first $n-1$ bits are the seed. Complete them to a vector $z$
of length $n$ with parity $1\oplus h$. This identifies seeds bijectively
with those vectors. The affine stream is the periodic extension of
$(z,z\oplus p)$ throughout the bits needed in the block. The ordinary
state returns unchanged after $2n$ steps.

In the coordinate system supplied by these affine streams, restoring
one changed feedback entry exchanges the two possible seeds whose
middle bits at that phase equal that address, exactly as in the
sparse-product construction. At phase $k$, the two vectors differ
at slots $k-1,k$ modulo $n$. Indeed the entire middle interval of
$n-2$ bits is specified, leaving precisely those two free subject to
parity. We next prove that, within each block type $h$, exactly two
transpositions meet, at one endpoint.

### Which transpositions can meet?

Suppose a common affine stream displays a first address $E_s$ at
phase $u$ and a second $E_t$ at phase $v$, for $s,t\in\{i,j\}$.
Distinct transpositions at the very same phase are disjoint.
After exchanging their roles if needed, take
$v-u\equiv k+\delta n\pmod {2n}$, with $0\le k\le n/2$ and
$\delta\in\{0,1\}$. On the first overlap we have

$$
E_s(k+r)\oplus E_t(r)=\delta p_{u+k+r},\qquad
1\le r\le n-k-2.
$$

Split at the at most two points where the threshold indicators in
$E_s,E_t$ change. At least one resulting interval has length 128
since $n\ge2048$. The first finite fact forces $k$ divisible by 128.
On all slots other than $r\equiv127\pmod{128}$ the two shifted masks
$p_{s+k+r},p_{t+r}$ now coincide. On a run of 128 positions they
have many ones, and so does $p_{u+k+r}$.

If $\delta=0$, the thresholds $n-s-k$ and $n-t$ must coincide.
Indeed if they differ on the overlap by a segment containing 128
consecutive positions, the equality fails. For precision, both
thresholds are multiples of 128. If $n-s-k\le0$, the first indicator
is already one while the second starts at zero for at least 128
positions. If $n-t>n-k-2$, the second indicator is always zero but
the first ends with at least $s-1$ ones. In the remaining case,
distinct thresholds give a full interval of disagreement. Thus
$k=t-s$. The same phase being excluded, $s=i,t=j,k=7n/16$.

If $\delta=1$, the two indicators must instead be opposite across
the overlap, since a long interval of agreement would make the
right-hand side zero there, except possibly at residue 127.
Both indicators are nondecreasing. To avoid a common initial segment
of zeros requires $n-s-k\le0$, since the first positive multiple
of 128 gives 127 initial positions, already ample. Similarly, to
avoid a common final segment of ones requires $t\le k$.
Hence $s=j,t=i$ and $7n/16\le k\le n/2$. On the other overlap
$E_s(r)=E_t(n-k+r)$ for $1\le r\le k-2$, because the two shifts
by $n$ cancel. But the thresholds $n-j$ and $k-i$ here differ by at
least $n/16$, and the second occurs at least $i-1$ positions before
the end. There is a nonexceptional even slot of disagreement, impossible.

For $\delta=0$ the other overlap reads
$E_s(r)\oplus E_t(n-k+r)=p_{u+r}$ for $1\le r\le k-2$.
With $s=i,t=j,k=j-i$ this says $p_{i+r}=p_{u+r}$.
It forces $u\equiv i\pmod n$. Otherwise set
$e=\nu_2((u-i)\bmod n)$. The interval of values $i+r+1$ includes,
for $e\le m-3$, an integer of valuation $e+1$. For $e=m-3$
use $n/4$, and for smaller $e$ the spacing $2^{e+2}$ suffices.
Translating that integer by $u-i$ changes its valuation to $e$.
For $e=m-2$ use $n/2$, and for $e=m-1$ use $n/2$ again, since
a translate to zero modulo $n$ corresponds to valuation $m$ in the
periodic mask. Each contradicts equality.

Thus the only possible contacts are at $(i,j)$ and $(i+n,j+n)$.
Their common streams have first $n$ bits $q$ and $q\oplus p$,
respectively. The two middle intervals determine every slot, so
these are unique. Their parities are zero and one, since $q$ repeats
an even number of times and $p$ has odd weight by telescoping.
Exactly one contact occurs for each $h$.

### Isolating the exceptional seeds

Let $S$ consist of the first $n-1$ bits of each of $q,q\oplus p$,
with either no change or a flip of both bits at $i-1,i$ or $j-1,j$.
These are six distinct seeds. They form the two three-vertex paths
just found. Define $\alpha=2a\bmod n$ and
$\Delta=e_{\alpha-1}\oplus e_{\alpha+1}$, with $e_x$ a single
bit at slot $x$. Put $S'=S\oplus\Delta$.
Here $\alpha\equiv84\pmod{128}$.

We need to know that seeds on either path do not participate in any
transposition of the other block type, and that $S'$ meets no
transposition at all. For a seed in $S\cup S'$, its affine stream
in either block type is the repetition of $q$ with the mask $p$
alternately present and absent on successive length-$n$ blocks,
up to changes in the slots

$$
i-1, i, j-1, j, n-1, \alpha-1,\alpha+1\pmod n.
$$

The slot $n-1$ allows for the choice of parity completion. Suppose
a middle interval at phase $u$ equals $E_s$. On the interval of
length $n-2$, the mask of the candidate stream changes at most once
and so does the threshold of $E_s$. The first finite fact, applied to
128 consecutive positions where neither changes, forces $u$ divisible
by 128. Now the two masks agree on nonexceptional slots whenever both
are present. Their indicators must agree too. Indeed the target
switches from zero to one with both runs of length at least $n/8-1$.
A reversed or constant indicator would disagree over at least one
such run up to a split, and different same-direction thresholds
would differ by at least 128. All these intervals contain more than
seven ordinary ones of the mask.

It follows that $u\equiv s\pmod n$ with the correct half to match
the mask. All slots other than $s-1,s$ are then checked, excluding
a wrong parity completion, either of the extra changes in $S'$, or
a change at the other contact. This proves both isolation statements.

Let $B_h$ denote the pure permutation of a $2n$-block with changed
feedback. It acts on its own three seeds as a 3-cycle, fixes the
other three and all of $S'$, and acts as an involution off $S$.
Four aligned blocks have types $h,1-h,1-h,h$. On the complement
of $S$ the two middle actions cancel and so do the outer two.
On $S$ the two actions commute and each is squared. Thus every
aligned group of $8n$ phases has the **same** permutation $D$ of
order three, consisting of two 3-cycles on $S$.

## Restoring the external forcing

Each address $a$ changes the forcing at $2a,2a+1$ and again half a
lap later, and likewise for $b$. In each half the two affected
groups have identical pure forcing strings and identical local pulse
positions. Indeed $a,b$ agree on their low $m+2$ bits and have equal
popcount parity, so the two group indices have equal parity.
Their group distance $|a-b|/(4n)$ is a multiple of three.

As in the switch construction, toggling two consecutive forcing
bits is equivalent to applying an involution $V$ at their start
and then running the ordinary two steps. The identical pure prefixes
in each half conjugate $V$ to the same involution $H$ at the start
of either affected group. If their distance is $l$, then the first
$H$ is followed by $D^l=I$ before the second $H$. Thus the two
corrections cancel globally in each half. The lap is
$D^{N/(8n)}$, a nonidentity power since the exponent is a power
of two. Its moving set is exactly $S$.

Within the interval between corrections, the moving seeds pass
through $S'$ instead of $S$. To check this, at the pulse phase
neither changed address nor its low-bit neighbor can match a
trajectory from $S$. This follows from the same distance test as
above, since the pulse phase is 84 modulo 128, and a one-bit
change cannot repair a distance of 41. On these states the middle
truth table has its ordinary parity derivative one in the low bit.
The two-step involution therefore toggles just state bit 1.
More explicitly, with $J$ the indicator of the changed entries and
$z=\lfloor v/2\rfloor$, the two-step input correction is
$$
V(v)=v\oplus2\oplus J(z)\oplus J(z\oplus1).
$$
This is the formula from Section 11 with the ordinary middle parity
included. In the length-$n$ parity completion, this toggles slots 1 and
$n-1$. Pulling this difference back through the affine prefix
rotates those two slots to $\alpha+1,\alpha-1$. Any preceding
transpositions in the prefix merely permute $S$ and leave $S'$
fixed in moving coordinates. Hence the conjugate $H$ carries
$S$ exactly to $S'$. This reasoning also applies in a group with
several pure blocks preceding the pulse.

## No reversed proposals

At the start of every group the moving trajectories are consequently
in $S$ or $S'$. Within a pure block, each feedback exchange preserves
the appropriate set in affine coordinates, so the bit emitted at any
phase is an affine stream bit of the indicated form. The choice
between $q$ and $q\oplus p$ stays fixed within each aligned $n$-bit
interval, since the two paths never mix. At a forcing pulse we may
use the virtual input $V$ instead. Only the second emitted low bit
may differ from the actual one in this replacement, and its residue
is 85. The mask choice does not change under $V$, which only adds
the two indicated exceptional slots after the affine pullback.

Thus every aligned 128-bit block is of the form in finite fact 2.
In particular the low seven bits of each proposed label are among
the allowed successors of the source position modulo 128. At the
end of the lap one may continue the trajectory from its new seed
in $S$, so this holds for windows crossing the boundary too.
Opposite arrows proposed by moving seeds would give opposite arrows
in the finite relation, which it does not contain. The seed-cover
criterion proves undirected coverage.

## Unboundedly many moving seeds in realizable cuts

The same construction can be run in many copies **at once**, using
the same residue certificate. Keep the orders and constants of the
theorem. Let

$$
X=\{x:10n/16\le x<14n/16,\quad x\equiv83\pmod {128}\}.
$$

This set has $L=n/512$ elements. For each subset $U\subseteq X$
whose size is a multiple of six, form a new length-$n$ template
$q^U=q\oplus 1_U$. Use this template in both halves of $W$ when
forming the corresponding pair of addresses $a_U,b_U$.

**Theorem.** For any nonempty family of $f$ distinct such subsets
use the union of all their address pairs as the switch set. The
return permutation consists of exactly $2f$ disjoint 3-cycles and
fixed points. Every unordered crossing pair is still covered.
Consequently the number of moving seeds in undirected solutions is
unbounded. In fact one can have at least

$$
6\sum_{k\ge0}\binom{L}{6k}\sim 2^{n/512}=N^{1/512}
$$

moving seeds. The asymptotic follows by averaging $(1+z)^L$ over
the six sixth roots of unity, since only $z=1$ has $|1+z|=2$.

**Proof.** Each change at $x\in X$ affects bit $x-s-1$ of the
address formed at $s=i$ or $j$. These indices are all even and
larger than $m+1$. The old values at them are the same bit $q_{83}$,
since these template slots occur before the wrap. Thus **all** the
addresses retain the original low $m+2$ bits and popcount parity.
Their changes modulo three vanish because every changed bit has
the same sign of change, the same power of two modulo three, and
the number of changes is a multiple of six. In particular all
addresses are congruent modulo $12n$. They are pairwise distinct.
For a fixed $s$ the variable positions encode the whole subset.
For different $s$, the unmodified middle strings differ at even
$r$ between $n-j$ and $n-i$, while all perturbations use odd $r$.

Here are the changes needed in the contact proof. When comparing
any two address strings, each has at most one new exceptional slot
per 128 consecutive positions. The distance 41 therefore still
forces $k$ divisible by 128. On either overlap the threshold
comparisons can now ignore residues 83 and 127. They still work
since neither mask can vanish throughout a long interval after
discarding those two residues. In particular $k=j-i$, the first
address is at $i$ and the second at $j$, with $\delta=0$.
The unwrapped overlap compares the same raw template positions
$j+1,\ldots,i+n-2$. It checks every slot of $X$ directly and thus
forces the two subsets to coincide. On the other overlap the
compared slots lie between $i$ and $j$, disjoint from $X$.
The proof locating the phases by the valuation of $u-i$ is
therefore unchanged.

The two contacts per copy are again in opposite block types because
the added weight is even. Each of the six seeds in a copy determines
its subset from its bits on $X$, once its choice of half is known.
The halves are distinguished by $p$ on ordinary even slots.
The same isolation argument works also against other copies.
The distance test still has ample margin after two further exceptions
per 128 positions. Once the phase and the half align, the omitted
slots are $s-1,s$. Every slot of $X$ is checked. A shifted seed may
have changed at a slot of residue 83, but it always has an additional
change at residue 85, which cannot be hidden by any subset. Thus all
the paths remain disjoint, and the shifted set is entirely outside
the transpositions. The block product $D$ now has one pair of
3-cycles for each copy.

In each half of the lap the $2f$ pulsed groups have identical
prefixes and pulse offsets. Their group indices are all congruent
modulo three. Hence between any two successive conjugate involutions
the intervening power of $D$ is the identity. Pairing the involutions
in chronological order cancels them all. The pulse calculation on
the moving seeds is unchanged, since the template distance bound
still excludes all changed addresses and their low-bit neighbors
at the pulse. Finally, residue 83 was already free in the finite
certificate. Every moving trajectory still obeys it, including in
the shifted copies. This proves undirected coverage.

# 19  Reproduction and remaining questions

From a clean source tree, run the following commands. The first check
includes the full census of 300,540,195 balanced cuts on 32 vertices.
The second validates the archived groups from the earlier 16-bit search.

```sh
make -j
make check-full
make verify-results
```

The following commands isolate three useful experiments.

```sh
./srg16 -i 0 --rows | ./realize --interior
./construct -n 10 | ./realize -n 10
python3 xor.py --rows | ./realize -W | ./realize -n 8
```

These commands compute a 65-edge interior of an 80-edge target,
verify the full 512-word Pascal cover on 1,024 vertices, and reconstruct
the 256-vertex rook complement. The general support solver accepts
orders through 10. The direct generator accepts orders through 30.
Use `-s` for one coefficient vector or `-S` for one seed.

## Nonlinear experiments

```sh
./exception --words > cover.hex
./pascal -an13 -f10 -f1210
./pairscan -j8 | diff -u results/undirected13.txt -
python3 sparse.py -n13 -m -u 10 1210
python3 -B tests/central.py
```

These generate the unique minimum cover, find its omission set,
classify all order-13 double flips, check one pair without a full lap,
and verify the finite part of the central-switch proof.

## Verifying the infinite constructions

```sh
make check-families
```

This checks the placement rule of Section 16 at three orders,
the four-address construction in Section 17 and the fixed template
of Section 18. The general theorems use mathematical arguments in
addition to the finite checks. No search over all possible orders
or all middle tables is involved.

## What the two catalogues count

The earlier 16-bit experiment varied the numbering of the graph
$\operatorname{SRG}(16,10,6,6)$. The order-13 experiment varies two
coordinates in a coloring of a complete bipartite graph. Their counts
have different denominators.

**The 16-bit minimum.** The complement has parameters $(16,5,0,2)$.
The neighbors of vertex 0 form an independent five-set. Each remaining
vertex corresponds to a different pair from that set, since two
neighbors of 0 have exactly one further common neighbor. Pair vertices
sharing an element cannot be adjacent. Degree five forces each pair
vertex to meet all three disjoint pairs. Thus choosing the neighbors
of 0 and assigning the ten pairs indexes all $\binom{15}{5}10!$
numberings without repetitions.

The original exhaustive run found 180,623 realizable numberings among
10,897,286,400. None admits six words. Exactly 280 admit seven, with
446,594 minimum groups in total. For example, this command verifies
one group by reconstructing its windows.

```sh
./realize 9478 2d72 f733 2deb 8159 22e4 07ae
```

The program `srg16` enumerates legal words as in Section 1. For a
chosen uncovered edge it branches over its possible words and bars
each earlier choice from later sibling branches. Packing edges whose
candidate word sets are disjoint gives a lower bound for pruning.
The archived groups are in `results/seven.txt`. Checking them verifies
positive witnesses. Repeating the exclusions requires the full scan
documented in the README. All seven-word groups share edges. A
disjoint group of seven or more words is impossible since across all
loopless words only one has 11 edges, all others have at least 12,
and $11+6\cdot12>80$.

**The 62 order-13 exceptions.** Here the minimum is computed separately
for each pair of changed entries. The table counts cuts with that
minimum, regardless of how many optimal groups they have.

| Words | 4081 | 4082 | 4083 | 4084 | 4085 | 4086 | 4087 | 4088 | 4089 | 4090 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cuts | 1 | 1 | 3 | 7 | 5 | 8 | 11 | 18 | 6 | 2 |

The individual certificates in `results/minimum13.txt` list the two
entries and one omission set per cut. The compressed method checks
feasibility independently of the optimizer. The short 19-candidate
argument in Section 10 applies specifically to entries 10 and 1,210.

## What remains open here

1. **Orders and density.** Is there a cut with undirected coverage
   but missing arrows at every sufficiently large order? Can the
   proportion of moving seeds stay bounded away from zero? Section 16
   proves an unbounded count and leaves both questions open. The
   smallest order for the phenomenon is still unknown.
2. **Classifying individual switches.** Section 12 settles the two
   central entries separately. Which other addresses work? Is there
   a simple criterion from the bits of $n$ and the address?
3. **Beyond endpoint permutivity.** Must every realizable cut with
   nonempty parts at $n\ge3$ change color when either endpoint bit
   flips? Section 15 rules out several forms of failure.
4. **Sharp constants.** Determine whether
   $(d-\log_2 a_d)\log_2 d/d$ has a limit. The upper bound on
   $a_d$ gives a lower limit of at least one.
5. **The relabeling bound.** Close the factor $(\log N)^{1/4}$ between
   the two bounds. The lower bound controls local dependencies and the
   upper bound pays for every permutation.
6. **Minimum layers.** Determine the minimum for the 256-vertex witness.
   The interval $[113,187]$ concerns one explicit numbering. A lower
   bound stronger than counting edges would be useful even without an
   exact minimum.

Each question concerns the same whole-word model. Selecting individual
cycles from a layer, deleting a self-loop after generating a word, or
requiring different layers to be disjoint changes the feasible set.
