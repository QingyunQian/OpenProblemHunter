# Exact physical support and the noise criterion

This appendix to the [width note](proof.md) gives a quantitative
connection between physical input noise and single-wire influence.
[Webster et al.](https://doi.org/10.1103/PhysRevResearch.4.013092)
establish the bounded-spread necessity, and [Huang, Theorem 1](https://github.com/xiaohuang-6/pc-6852-lagrangian-barrier-css-gates/blob/d1f6c0f89443b43255d2d06f1859620aad1bcbdc/proof.md)
gives a two-sided sufficiency bound. The covering proof below
generalizes the argument of [Shi, §7](https://github.com/shiy1022/pc6852-cyclic/blob/dc4bc830f957c53cb2734b416ed34076501f7981/proof.md#7-physical-noise-before-recovery).
The additional counting argument bounds reverse cardinality from
forward cardinality alone and supplies an exponential lower example.

Let $U$ act on a full register of qubits. Write $T_i$ for the smallest
set of output qubits supporting the entire matrix algebra obtained by
conjugating all operators on input $i$ by $U$. Put
$s=\max_i |T_i|$. The corresponding graph for $U^\dagger$ is
the transpose, by conjugating the commutation test for disjoint support.

Assume every physical input wire is a possible fault location and
the gate is ideal. The random input set $F$ satisfies
$\Pr[A\subseteq F]\le p^{|A|}$ for every $A$. On that set allow an
arbitrary joint channel tensored with identity on the complement.
Test the actual random conjugated channel before recovery, with no
change of representative on code states. In particular any single-site
unitary is an admissible conditional fault.

Let $b=\max_q |\{i:q\in T_i\}|$. For each input $i$ there is a
single-site unitary whose conjugate has support exactly $T_i$.
For each $q\in T_i$ the real vectors $(u,v,w)$ for which
$U(uX_i+vY_i+wZ_i)U^\dagger$ misses $q$ form a proper linear subspace.
A finite union of such subspaces cannot fill $\mathbb R^3$. Normalize
a vector outside the union, giving a Hermitian unitary.

If the output law has rate at most $f(p)<1$, choose this fault with
probability $p$ and do nothing otherwise. Testing its full support yields
$p\le f(p)^{|T_i|}$. For a fixed output $q$, take mutually exclusive
single-input faults on its $b_q$ predecessors, each with probability
$\min(p,1/b_q)$. Each chosen fault hits $q$, giving
$\min(1,b_qp)\le f(p)$. For every common admissible $p\in(0,1)$ we obtain

$$
     s\le\frac{\log p}{\log f(p)},\qquad
     b\le f(p)/p.                                                \tag{6}
$$

A single common bound below
one at a single positive input rate suffices for these necessary
conditions. Any uniform rate in the question yields uniform constants.
If a problem permits an unbounded collection of generators with no common
rate, (6) applies separately and no uniform bound follows from it alone.

Conversely, the propagated channel is supported inside
$\bigcup_{i\in F}T_i$, as follows by expanding its Kraus operators.
To cover a specified output set of size $w$, choose the first uncovered
output and branch over at most $b$ possible faulty predecessors.
Each branch uses a new input and covers at most $s$ outputs. At depth
$\lceil w/s\rceil$ this gives at most $b^{\lceil w/s\rceil}$ prefixes.
Each prefix requires $\lceil w/s\rceil$ distinct designated inputs
to be faulty. The union bound gives

$$
 \Pr[A\subseteq\operatorname{supp}(E)]\le
 (bp)^{\lceil w/s\rceil}\le ((bp)^{1/s})^w
 \qquad (bp<1).                                                 \tag{7}
$$

This is the general form of the covering argument used by Shi for
$s=b=2$. The exponent $1/s$ for actual maximal cone size $s$ cannot
be improved, by the first test in (6). If the code has a threshold
$p_{\rm th}$ for that physical noise model with a chosen ideal recovery,
then $(bp)^{1/s}<p_{\rm th}$ suffices for its threshold implication.

## One-sided cardinality already suffices for finite qubit unitaries

For completeness, no independent bound on $b$ is needed when the map
is a unitary on the full qubit register. The following coarse bound
uses only $s$. Define

$$
 B_s(s)=s,\qquad B_s(r)=r+s4^r B_s(r+1)\quad(1\le r<s).
$$

We show that for each nonempty output set $R$ of size $r\le s$,
at most $B_s(r)$ input indices satisfy $R\subseteq T_i$.
In particular $b\le B_s(1)$.

Write $\mathcal A_i=U\mathcal M_iU^\dagger$, where $\mathcal M_i$
is the matrix algebra on input $i$. These algebras commute
with one another for distinct inputs and generate the entire output
matrix algebra. At most $r$ input algebras are supported within $R$,
by comparing the dimension $4^h$ of the joint algebra for $h$ inputs
with $4^r$. This proves the initial case $r=s$.

For $r<s$, expand each element of every $\mathcal A_j$ in the Pauli
basis outside $R$, keeping its matrix coefficients on $R$. The
collection of these coefficients generates the full matrix algebra
on $R$. Otherwise all $\mathcal A_j$ would lie in a proper algebra
on $R$ tensored with arbitrary outside matrices. Choose a linear
basis from this collection for its span, retaining at most $4^r$
source indices $j$. Put $L=\bigcup_j(T_j\setminus R)$ over these
chosen sources, so $|L|\le s4^r$.

Suppose $R\subsetneq T_i$ and $T_i\cap L=\varnothing$. This $i$ is
distinct from each chosen source. Its exterior support and the exterior
support of any chosen source are disjoint. Expanding the commutator of
an element of $\mathcal A_i$ with an element of $\mathcal A_j$ on
these two disjoint exteriors, linear independence of the tensor products
of exterior basis matrices forces all their coefficients on $R$ to
commute pairwise. Hence each coefficient from $\mathcal A_i$ commutes
with the entire chosen basis and thus the full matrix algebra on $R$.
It is scalar, contradicting $R\subseteq T_i$. Every strict superset
therefore contains $R\cup\{x\}$ for some $x\in L$. Induction gives
the stated recurrence. The argument is a counting application of the
support-algebra commutation principle in
[Gross, Nesme, Vogts and Werner, §7.1](https://arxiv.org/pdf/0910.3675#page=20).

### The exact small case

For $s\le 2$ there is a sharper statement. After matching inputs to
outputs by a permutation, $U$ is a tensor product of one- and two-qubit
unitaries up to phase. In particular $b\le 2$.

To prove it, take any output $q$. The single-site coefficient algebras
there of the different inputs must together generate $\mathcal M_q$.
They are unital star algebras, so each nonscalar one is either all of
$\mathcal M_q$ or is diagonal in some basis. Indeed a nonscalar
Hermitian element yields two rank-one spectral projections, and any
nondiagonal element in that basis then gives both matrix units by
multiplication and taking adjoints. If one input supplies the full
algebra, every other input touching $q$ must share a second output
with that input by the disjoint-exterior commutation argument. If
none does, two of the diagonal algebras must fail to commute and hence
share a second output. No other input touching $q$ can avoid that
output, since it would commute on $q$ with both and hence be scalar.
Thus all inputs meeting $q$ either lie over $q$ alone or share the
same pair of outputs. In particular every two-wire support is isolated
from all other supports except identical ones, by applying the same
argument to both its endpoints.

All outputs are covered, and dimension bounds each component's number
of inputs by its number of outputs. The totals agree so equality holds
componentwise. The image algebra on each component fills the component
matrix algebra. A full matrix star isomorphism is implemented by a
unitary, as one sees by mapping its matrix units to an orthonormal
basis with the corresponding relative phases. After factoring out these
component unitaries and the permutation, the remaining unitary commutes
with every input algebra and is a phase. In this case the input
intersection graph has cliques of size at most two. The last test of
the [continuous-control appendix](continuity.md) already gives
single-call finiteness at $d\ge3$.

### An exponential separation

The reverse degree can be exponentially larger than the forward degree.
Take $2^h$ binary inputs on the leaves of a complete binary tree.
Output the total parity and for each internal vertex the parity of
its left subtree. These $2^h$ bits determine all original inputs by
descending from the root, so the linear permutation gives a unitary.
An input $X$ toggles the total parity and just the ancestor parities
containing that leaf. An input $Z$ gives the phase of the reconstructed
leaf. Reconstruction starts with the total parity if the path always
goes right, and otherwise with the left-subtree parity at the last
left turn. In both cases XOR this value with the left-subtree
parities for all the subsequent right turns. The union
of the $X$ and $Z$ supports need not include all intermediate right
turns. Its size is at most $h+1$, and the all-right leaf attains this
size. The total output parity depends on every input, so
$s=h+1$ and $b=2^h$. This proves the exponential lower example without
claiming optimality of the recurrence.
