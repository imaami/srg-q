# Cyclic windows and strongly regular graphs

A cyclic word of length $N=2^n$ assigns one arrow to each position by
reading the next $n$ bits, starting with that position. How much freedom
does a union of whole words have? The central distinction is between
counting arrows, checking whether an arrow can occur, and choosing a
small group of words to cover a graph. They have different answers.

## Results at a glance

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
  word. Nonlinear cuts give additional solutions at 64 vertices.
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

# 3  The complete linear laws for cyclic window counts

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

# 4  The unique affine cut, even with one orientation per edge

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
of machine covers. The general question whether every undirected balanced
cut at $N\ge8$ also admits bidirectional coverage remains open here.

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

# 9  Deleting one edge and the simple-graph affine hull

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

# 10  Reproduction and remaining questions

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

The first graph has 111 legal words yet only 65 of its 80 edges are
covered by their combined union. The next command generates all 512 legal
1,024-bit Pascal words and checks their union. The last reconstructs the
256-vertex example. The exact support solver handles orders through 10.
The direct generator accepts orders through 30, with output size a
practical constraint. Its all-word mode prints $N^2/2$ bits before
formatting. Use `-s` for one coefficient vector.

## What remains open here

1. **Nonlinear cuts.** For $N\ge8$, does undirected coverage of a balanced
   complete bipartite graph force bidirectional coverage? A counterexample
   in the endpoint-bipermutive class would have a nonidentity one-lap
   permutation whose moving seeds form an independent set in the seed
   graph. The 64-vertex nonlinear examples have identity permutation.
2. **The relabeling bound.** Close the factor $(\log N)^{1/4}$ between
   the two bounds. The lower bound controls local dependencies and the
   upper bound pays for every permutation.
3. **Minimum layers.** Determine the minimum for the 256-vertex witness.
   The interval $[113,187]$ concerns one explicit numbering. A lower
   bound stronger than counting edges would be useful even without an
   exact minimum.

Each question concerns the same whole-word model. Selecting individual
cycles from a layer, deleting a self-loop after generating a word, or
requiring different layers to be disjoint changes the feasible set.
