# Necessary conditions for dense logical generators of bounded spread

Partial result for [PC-6852](https://openrsi.foundation/openrsi-physics/commons/p/PC-006852/).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Scope

[Yueheng Shi's submission #11041](https://github.com/OpenRSI-Foundation/physics-commons/issues/11041)
proposes an affirmative construction under per-generator noise preservation,
with a growing logical register and size-dependent compilation lengths.
The [pinned proof](https://github.com/shiy1022/pc6852-cyclic/blob/dc4bc830f957c53cb2734b416ed34076501f7981/proof.md)
is the source of that construction and its threshold, universality and
compilation claims. Here we ask how much logical width is necessary.

The [noise and influence appendix](cones.md) specifies the precise
input fault model giving the spread bound. The [separation appendix](separation.md)
constructs a thresholded example where the classwise condition adds
information. The [continuous-control appendix](continuity.md) treats
the different question of whether the single-call logical image can
vary continuously. [Finite checks](checks.md) accompany these notes.

Consider a qubit stabilizer code encoding $k\ge 1$ qubits per block.
Allow any positive number $m$ of identical blocks, including $m=1$.
Each generator is a unitary on their full physical tensor product,
preserves its code exactly and sends the full operator algebra of each
input wire into at most $s$ outputs. We use the same $s$ for all
generators, measured on the entire register. The generators may couple
blocks. Suppose their actions on all $mk$ free logical qubits generate
a dense subgroup of $\mathrm{PU}(2^{mk})$.

For a nonidentity logical Pauli class $P$ of **one** block let $w(P)$ be
its minimum representative weight, and $\delta(P)$ its fractional
disjointness as defined below. Write $d=\min w(P)$, $D=\max w(P)$,
$\delta_{\min}=\min\delta(P)$ and $\delta_{\max}=\max\delta(P)$.
Our necessary conditions include

$$
 \frac Dd,\ \frac{\delta_{\max}}{\delta_{\min}}
 \ \le\ \sum_{i=0}^{2k-1}s^i,\qquad
 \delta_{\min}\le s^{2k+1},\qquad
 \delta_{\max}\le s^{4k}.                                      \tag{1}
$$

The exponents use the width of one block, even if $m$ grows arbitrarily.
In particular for $s>1$ we need $k\ge \tfrac14\log_s\delta_{\max}$.
A *single* logical class per code with unbounded fractional disjointness
rules out fixed-width, uniformly bounded-spread generators along such a
sequence. This applies even if the least disjoint class stays bounded.
The argument does not require the distance to grow or assume any decoder.
For a family with linear distance the elementary bound
$\delta_{\max}\le n/d$ can make this obstruction weak.
The fixed-width existence question in that regime remains open here.

We impose density on the entire logical register. A promise that auxiliary
logical qubits enter in prescribed states, postselection, intermediate
nonunitary gadgets inside a generator or universality only on a designated
subsystem would need separate treatment. Exact recovery acting identically
on the code between calls leaves the ideal logical group unchanged.

## Representative distributions and transport

Identify the projective logical Pauli group with $V=\mathbb F_2^{2k}$
and choose Hermitian matrix representatives at the logical level.
Let $\mu$ range over probability distributions on physical Pauli
representatives of $P$, ignoring phases. Define

$$
  a(P)=\min_\mu\max_{x\in[n]}\Pr_\mu[x\in\operatorname{supp}(P')],
  \qquad \delta(P)=1/a(P)\quad(P\ne0).
$$

Set $a(0)=w(0)=0$. All minima exist by finiteness and compactness.
Rescaling probabilities to give each coordinate capacity one yields
the classwise packing linear program of
[Bostanci and Kubica, Theorem 5 and Proposition 6](https://arxiv.org/pdf/2108.04738#page=7).
This formulation allows multiplicities. Any uniform collection of
distinct representatives $\mathcal A$ with occupation at most $c$ per coordinate
has $\delta(P)\ge |\mathcal A|/c$. Thus the two separate upper bounds
in (1) on $\delta_{\min}$ and $\delta_{\max}$ apply also to the
corresponding distinct-representative packings. We use the fractional
definition in the ratio bound and in all transport arguments.
Summing occupation probabilities gives $w(P)\delta(P)\le n$.
The following two triangle inequalities follow by multiplying
representatives and, for $a$, taking independent draws and a union bound.

$$
 w(P+Q)\le w(P)+w(Q),\qquad a(P+Q)\le a(P)+a(Q).
$$

Write $T_i$ for the support of the full image algebra
$U\mathcal M_iU^\dagger$, where $\mathcal M_i$ consists of all
single-wire matrices on input $i$. Its size is at most $s$. This
definition also agrees with maximizing the image support of one
arbitrary single-wire unitary, as shown in the [noise appendix](cones.md).
The corresponding input-output incidence matrix for $U^\dagger$ is
the transpose. Indeed $q\notin T_i$ precisely when every matrix in
$U\mathcal M_iU^\dagger$ commutes with every output matrix on $q$.
Conjugate this condition back by $U^\dagger$.

For $m$ blocks write the logical action as $\bar U$. Suppose the
coefficient

$$
 2^{-mk}\operatorname{Tr}(R\bar U P\bar U^\dagger)
$$

is nonzero for projective logical Paulis $P,R$, now on all $m$ blocks.
Each physical representative $P'$ maps to an operator supported on
$\bigcup_{i\in\operatorname{supp}(P')} T_i$. Expand this operator in
physical Paulis on that union and compress to the code. Each summand
either anticommutes with some check and compresses to zero, or
represents a logical Pauli up to phase. Orthogonality of the logical
Paulis forces at least one term representing $R$. This works separately
for **every** representative of $P$.

In particular $w(R)\le s w(P)$ on the full register. Applying the
same reasoning in reverse to the nonzero coefficient of $P$ in
$\bar U^\dagger R\bar U$, start with an optimal random representative of
$R$ and deterministically select a representative of $P$ from each
backward union. For each original input $i$ its selection probability
is at most $\sum_{q\in T_i}\Pr[q\text{ occupied}]\le s a(R)$.
This gives the two directed inequalities

$$
    w(R)\le s w(P),\qquad \delta(R)\le s\delta(P).                 \tag{2}
$$

The second assertion uses nonidentity classes. Equivalently $a$ grows
by at most $s$ along coefficients of the **inverse** logical action.
Only the forward bound for $U$ was used.
For products of identical stabilizer codes the full weight is the sum
of component weights, and $a$ is the maximum of the component values.
The lower bound for $a$ follows by taking marginals and the upper bound
by taking product distributions. In particular each component of an
output Pauli has weight and $a$ bounded by the respective full quantities.

One direct consequence of (2) concerns a compiled word that approximates
a target taking $P$ to $R$ under conjugation. If its unhalved diamond
norm error is below one, the indicated coefficient must be nonzero.
Test the channels on $P/2^{mk}$ against $R$, using trace norm one and
operator norm one respectively. For a word of length $t$ formed from
the stated generators, the full physical forward bound is $s^t$, so

$$
 s^t\ \ge\ \max\{w(R)/w(P),\,\delta(R)/\delta(P)\}.              \tag{3}
$$

For inverse letters to be charged at the same cost we require the
same forward bound on those letters. The unitaries may be composed
without the intervening ideal recoveries when evaluating this ideal
logical action. No claim about actual accumulated errors is needed.

## Weight and disjointness at every rank

For $c=w$ or $a$ define the successive minima

$$
  W_c(t)=\operatorname{span}_{\mathbb F_2}\{P\in V:c(P)\le t\},
  \qquad t_j(c)=\min\{t:\dim W_c(t)\ge j\}.
$$

We claim that density forces

$$
         t_{j+1}(c)\le s\,t_j(c)\qquad (1\le j<2k).              \tag{4}
$$

In fact, suppose $W=W_c(t)=W_c(st)$ is nonzero and proper.
The complex span $\mathcal A$ of the logical Paulis in $W^{\oplus m}$
is a unital matrix algebra because $W$ is closed under addition.
It contains a nonidentity Pauli but misses another. It is generated as
an algebra by the individual one-block classes with $c(P)\le t$,
inserted in arbitrary blocks. For $w$ conjugate by $\bar U$, and for
$a$ conjugate by $\bar U^\dagger$. By the transport argument each
Pauli term in the image of such a generator has all components in
$W_c(st)=W$. Therefore the image of $\mathcal A$ is contained in
$\mathcal A$, hence equal by dimension. Every generated logical unitary
normalizes $\mathcal A$, as does the closure. This rules out density,
since a unitary can conjugate a nonidentity Pauli in the algebra to a
missing one, both having equal positive and negative eigenspace dimensions.
This proves (4) by setting $t=t_j(c)$ if the inequality fails.

Choose a basis greedily by increasing $c$. Its $j$th value is
$t_j(c)\le s^{j-1}t_1(c)$. Any element is a sum of a subset of these
basis elements. The two triangle inequalities and
$t_1(w)=d,\ t_1(a)=1/\delta_{\max}$ give the first two ratio bounds
in (1). More precisely the actual successive minima can be used in
place of their geometric bounds.

## Crossing the two bases

Take single-block logical Paulis $P,Q$ on arbitrary, possibly different
blocks. Choose a weight-$w(P)$ representative $P'$ and an optimal
random representative $Q'$ of $Q$. Write $UP'U^\dagger$ as a product
of mutually commuting factors $F_i$, one per occupied input, supported
in the corresponding $T_i$. In the group commutator

$$
    (UP'U^\dagger) Q' (UP'U^\dagger)^\dagger (Q')^\dagger
$$

all factors missing $Q'$ cancel. The remaining support lies in the
union of the touched $T_i$, since $Q'$ is a tensor product of single-site
Paulis. Even with overlapping cones the expected union size is at most

$$
   \sum_{i\in\operatorname{supp}(P')} |T_i|
      \sum_{q\in T_i}\Pr[q\in\operatorname{supp}(Q')]
       \ \le\ s^2 w(P)a(Q).
$$

If this is strictly below $d$, some representative has commutator
support below $d$. The product code has distance $d$. Detection and
code preservation force the logical commutator to be a scalar phase.
If this holds against a Pauli basis $Q$ in each block, the logical
image of $P$ is a Pauli up to phase. Indeed the Pauli conjugations
are simultaneously diagonal in the Pauli matrix basis and separate
every pair of labels by nondegeneracy of the commutation form.

Consequently, choosing a weight basis for $P$ and a possibly different
$a$ basis for $Q$, density requires

$$
    s^2 t_{2k}(w)t_{2k}(a)\ \ge\ d.                              \tag{5}
$$

Otherwise **each** generator maps an entire Pauli basis on all blocks
to Paulis, so all generators are logical Cliffords. The projective
Clifford group is finite, which contradicts density.
Substituting (4) twice gives $\delta_{\max}\le s^{4k}$. Using only
$t_{2k}(a)\le 1/\delta_{\min}$ and (4) for weight instead gives
$\delta_{\min}\le s^{2k+1}$. This proves (1). At $s=1$ and $d>1$
these bounds already exclude density, since each class can avoid any
specified single site by cleaning and mixing these representatives
gives $\delta(P)>1$.

## Application to Shi's cyclic code

Use the construction and notation of
[Shi, §§2–5](https://github.com/shiy1022/pc6852-cyclic/blob/dc4bc830f957c53cb2734b416ed34076501f7981/proof.md#2-two-seed-encodings).
In the 15-qubit seed, each nonzero binary linear form $\ell$ on
$\mathbb F_2^4$ defines the seven nonzero points of its kernel.
The indicator of this set belongs to $J_4+A_4$, giving a logical $X$.
It has odd weight and the seven labels sum to zero, giving a logical
$Z$ on exactly the same support. Their product gives $Y$ there too.
Each nonzero point belongs to seven of the fifteen kernels.

Take an arbitrary nonidentity logical Pauli of the whole cyclic
register. At an outer-conversion boundary all inner blocks are intact.
At a rotation boundary choose an outer representative avoiding the
one exceptional block using Steane erasure correction, including
the completed one-qubit frame rotations. Thus in every slot the
chosen representative uses only intact $B_r$ blocks. On each of
the $r$ concatenation levels choose one of the fifteen forms, using
that same choice simultaneously for all active nodes on the level.
On an active node place the same required Pauli on the seven selected
children, and on inactive nodes place identity. Distinct sequences of
forms give distinct representatives, since a first differing kernel
changes the active child pattern of at least one active node and every
active child has active descendants. Each leaf is used by at most $7^r$
of the $15^r$ sequences.

In the other direction a logical $X$ on slot zero must have weight at
least $7^{r+1}$ **inside that slot** on its $15^{r+1}$ physical wires.
Summing occupancy within the slot yields

$$
         (15/7)^r\le\delta_{\min}\le(15/7)^{r+1}.                 \tag{8}
$$

The lower packing is already a set of distinct representatives with
one common overlap bound for all classes. Thus (8) also holds under
the distinct-representative convention.

There is an optional choice of the outer linear conversion in Shi's
construction for which $\delta_{\min}=(15/7)^r$ and $d=3^r$.
First send a basis of $A_4$ and $J_4$ to five distinct standard
coordinate vectors by an invertible binary map. Then perform the map
from those coordinates to the prescribed Steane and ancillary vectors.
Both maps decompose into a constant number of outer CNOTs. At the
boundary between them a single $B_r$ carries the whole slot's logical
qubit, with the other inner blocks in fixed states. Its $X$ class
forces the matching upper bound by the same occupancy argument, and
its $Z$ class gives weight $3^r$. Shi's lower bound on distance gives
equality. This specifies a permitted path, without assuming that the
original finite verification used it.

For every version of the original path, the slot-zero $Z$ has fractional
disjointness exactly $5^{r+1}$. The 35 triples $\{u,v,u+v\}$ on the
15 nonzero points each give a logical $Z$, with each point in seven
triples. Applying this choice at each of the $r+1$ levels gives the
lower bound. Its weight $3^{r+1}$ inside the slot gives the upper bound.
The slot-zero $X$ has value $(15/7)^{r+1}$ by the kernel construction.
Thus both $D/d$ and $\delta_{\max}/\delta_{\min}$ are at least
$(7/3)^{r+1}$. For $s=2$, (1) yields

$$
      k\ge \tfrac12\log_2\!\left(1+(7/3)^{r+1}\right).
$$

Shi achieves $k=\Theta(r)$ with parallel inner encoding. The scale is
therefore necessary for any register exhibiting these ratios, even
with arbitrarily many identical blocks available for interblock gates.
Equation (3) also gives a disjointness-based cost for mapping the
slot-zero $X$ to its $Z$, in the direction opposite to the weight test
used in Shi's §9.

### Fixing extra stabilizers cannot compress the width arbitrarily

Let a child stabilizer code arise from a parent by adjoining commuting
logical Pauli constraints with consistent signs. If $S\subseteq S'$
are their projective stabilizer spaces, then a nontrivial child logical
representative belongs to $(S')^\perp\setminus S'$, a subset of
$S^\perp\setminus S$. All its representatives modulo $S$ remain
representatives of the same child class modulo $S'$. Consequently

$$
      \delta_{\min}(\mathrm{child})\ge
      \delta_{\min}(\mathrm{parent}).
$$

The parent may itself be a product of arbitrarily many identical
cyclic registers, whose fractional minimum is unchanged by the product
formula for $a$. The constraints may couple slots and registers. If
$k'\ge1$ free qubits remain in the entire child code, **any newly
chosen** dense logical generating set of spread $s>1$ must satisfy

$$
          k'\ \ge\ \frac{r\log_s(15/7)-1}{2}.                   \tag{9}
$$

The same conclusion holds if the child is then used as a block in
interblock gates on many identical copies, with $k'$ per child block.
This rules out fixing almost all slots by arbitrary stabilizer
constraints to get a bounded-width version of Shi's construction.
It places no restriction on general nonstabilizer ancilla promises.

A related bound survives when only some parent classes have large
fractional disjointness. Suppose $c$ independent constraints are
added and $2c+1$ independent parent classes have $\delta\ge L$.
In their span impose commutation with the $c$ constraints. At most
$c$ independent linear equations remain. Row reduction gives a kernel
basis whose elements use at most $c+1$ of the original classes each,
one free variable and at most $c$ pivots. The kernel has dimension at
least $c+1$, so some basis element is outside the $c$-dimensional
constraint span. Its child class has $\delta\ge L/(c+1)$ by the triangle
inequality for $a$ and inclusion of representatives. Hence
$s^{4k'}\ge L/(c+1)$ is necessary.

## Relation to existing results and remaining scope

* [Jochym-O'Connor, Kubica and Yoder](https://arxiv.org/abs/1710.07256)
  developed disjointness, averaging and iterated commutators to bound
  Clifford-hierarchy levels for transversal and shallow gates.
  [Bostanci and Kubica](https://arxiv.org/abs/2108.04738) give the packing
  LP and concatenation bounds, including Proposition 9. We use their
  classwise LP and prove its transport along individual nonzero transfer
  coefficients. Our obstruction compares two whole Pauli bases selected
  by different costs.
* [Webster, Vasmer, Scruby and Bartlett, journal version, Theorem 2
  and Corollary 1](https://doi.org/10.1103/PhysRevResearch.4.013092)
  relate bounded spread and divergent disjointness. A conclusion about
  the images of minimum-weight Paulis under separate generators does
  not by itself supply a common invariant finite Pauli group. For example,
  in two identical blocks a minimum representative in each block has
  product of minimum weight $2d$ for its class. Even adjoining identity,
  the weight-$d$ classes need not form a subgroup. The image of such a
  class under a single gate can also have weight greater than $d$.
  On two Steane blocks, transversal CNOT takes the control logical
  $X$ of minimum weight three to $X\otimes X$ of minimum weight six.
  Under per-size density with unbounded word length these issues prevent
  iteration of the minimum-weight test alone. Their
  [preprint, §II and Appendix B](https://arxiv.org/pdf/2012.05260)
  discusses family-level relative weight. Shi's §9 explains the
  distinction between bounded-length products and per-size density.
  The finite-rank stabilization in (4) supplies an invariant algebra
  without any restriction on compilation lengths. It also identifies
  explicit dependence on width in these sufficient obstructions.
* [Huang, #4160](https://github.com/xiaohuang-6/pc-6852-lagrangian-barrier-css-gates/blob/d1f6c0f89443b43255d2d06f1859620aad1bcbdc/proof.md)
  gives a two-sided spread criterion, CSS phase inequalities and a
  normalizer obstruction from an invariant Pauli subgroup. The algebra
  used here is forced by a gap in successive minima and works for
  general stabilizer codes and arbitrary unitary generators.
  [Shi, #11010](https://github.com/OpenRSI-Foundation/physics-commons/issues/11010)
  uses a different obstruction for bounded-spread Clifford gates on a
  particular algebraic-geometry family.
* [Holmes, discussion of Pauli reach](https://arxiv.org/pdf/2606.13521#page=8)
  and Shi's §9 bound compilation depth by weights. Equations (1),
  (4) and (5) test whether a generating set can be dense even with
  unrestricted word length. The depth-one, varying-partition setting
  of [Dua et al.](https://arxiv.org/abs/2610.06730) is included when
  all physical gate sizes are uniformly bounded.
* [Barizien, Jacinto and Sangouard](https://arxiv.org/abs/2507.05408)
  exclude shallow universal generators on classical stabilizer codes
  under their circuit assumptions. [Lu and Liu, Appendix G,
  Proposition G1](https://arxiv.org/pdf/2612.02000v2#page=22)
  derive a weight-based obstruction to dense generation on rectangular
  Bacon–Shor subsystem codes by protecting one logical axis.
  Equations (4) and (5) are stated for subspace stabilizer codes
  with arbitrary logical width. They use all ranks of a filtration and
  the second, fractional-disjointness cost. We make no subsystem claim.

This note concerns physical input noise and exact code-preserving
unitaries. It gives neither a threshold for noisy recovery circuits
nor a general impossibility theorem for bounded logical width with
bounded classwise disjointness. The literature comparison records
the closest identified arguments and makes no claim of exhaustive
priority verification.
