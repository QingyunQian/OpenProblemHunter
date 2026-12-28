# A distance ceiling for one logical qubit with gate-dependent matchings

Partial result for [PC-6852](https://openrsi.foundation/openrsi-physics/commons/p/PC-006852/).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## 1. Statement

**Theorem.** Let a binary stabilizer subspace code encode exactly one
free logical qubit in the entire register. If its distance is at least
97, its code-preserving depth-one layers of one- and two-qubit
unitaries cannot generate a dense logical group in $\mathrm{PU}(2)$.
Each layer may use its own arbitrary matching. In fact either all the
layers act as logical Cliffords or there is a single unoriented logical
Pauli axis preserved by every layer.

Here a layer is a tensor product of unitaries on disjoint sets of one
or two positions of the same register. A two-qubit SWAP is allowed as
one factor. No extra wire permutation is bundled with a layer. Each
generator must preserve the code. The proof allows arbitrarily many
generators, arbitrarily long products and ideal recovery acting
identically on the code between generators. A fixed stabilizer ancilla
returned to its original state can be included in the code. The
statement is about total logical width one. Joint generators on two
or more freely occupied code blocks are outside this theorem.

In particular a growing-distance family in this model is excluded
even when every logical Pauli class has bounded fractional
disjointness. No asymmetry, geometric locality, CSS structure,
specific physical gate alphabet or check-weight hypothesis is required.
The numerical constant is a sufficient bound from the proof.

The argument combines three facts. Dense generation forces two light
logical Pauli axes. For a word in just two members of the library,
the union of their two interaction matchings is a collection of paths
and cycles. By removing a small set of sites in the support of a
conjugated light Pauli one can apply a transversal hierarchy argument
to its commutators. For one logical qubit, a short list of words
then forces common preservation of an axis.

## 2. Short representatives

Identify the three nontrivial projective logical Paulis with the three
coordinate axes, using a fixed Pauli frame. Let $w(P)$ denote the
minimum weight of a physical Pauli representative of $P$. The least
of these three weights is the code distance $d$.

For a code-preserving unitary $U$, write $\bar U$ for its logical
action. If $P'$ represents $P$, expand $UP'U^\dagger$ in physical
Paulis on its support. A summand either anticommutes with a check and
compresses to zero on the code, or represents a logical Pauli up to
phase. Thus each nonzero logical Pauli coefficient of
$\bar U P\bar U^\dagger$ requires a physical representative on that
support.

Choose $P_1$ of weight $d$. If no other nonidentity class has weight
at most $2d$, each layer sends $P_1$ to $\pm P_1$. Indeed a layer
can at most double its weight, and its conjugate is Hermitian,
traceless and unitary on the logical qubit. This gives the claimed
common axis immediately. Henceforth suppose that there is also an
axis $P_2\ne P_1$ with $w(P_2)\le 2d$. These two axes are orthogonal
in the real three-dimensional space of traceless Hermitian logical
matrices, with inner product $\operatorname{Tr}(AB)/2$.

This is the one-qubit weight argument from
[the earlier width submission #12112](https://github.com/OpenRSI-Foundation/physics-commons/issues/12112).
The next steps need no bound on the number of physical qubits.

## 3. A hierarchy test after cleaning a separator

Use $\mathcal C_1$ for the Pauli group up to phase, and
$\mathcal C_{j+1}$ for unitaries conjugating each Pauli into
$\mathcal C_j$. The levels are nested and right multiplication by a
Pauli preserves each level. These follow at once from the definition
and the fact that Paulis normalize the Pauli group. All hierarchy
statements below concern the induced logical unitary.

We give the short versions of two standard facts used here.

* **Cleaning.** Any logical Pauli has a representative avoiding any
  set $E$ of fewer than $d$ physical sites. Let $S$ be the binary
  symplectic stabilizer space and $S_E$ its restriction to $E$.
  Any element of $S_E^\perp$, extended by zero outside $E$, is in
  the normalizer and hence in $S$ by distance. The restriction to
  $E$ of a logical representative therefore belongs to
  $(S_E^\perp)^\perp=S_E$. A stabilizer clears it.
* **Transversal products.** A code-preserving unitary that factors
  over $m$ disjoint regions of size below $d$ and is identity off
  their union lies logically in $\mathcal C_{m+1}$. At $m=0$
  it is scalar. For each logical Pauli $Q$, clean its representative
  $Q'$ off one region. In the group commutator
  $[V,Q']=VQ'V^\dagger(Q')^\dagger$ the corresponding factor cancels.
  Since $Q'$ itself factors, the result still factors on the remaining
  $m-1$ regions. It preserves the code. By induction its logical action
  lies in $\mathcal C_m$. Right multiplication by $Q$ proves the
  claim. The separate factors need not preserve the code.

This elementary finite-level test suffices in place of sharper
disjointness estimates for transversal gates, such as
[Jochym-O'Connor, Kubica and Yoder](https://arxiv.org/abs/1710.07256).

**Separator lemma.** Let $W$ be a depth-$t$ circuit of matchings,
$t\ge1$, whose union graph on physical positions has maximum degree
two. Assume $W$ preserves the code. Given a nonidentity logical Pauli
$P$ with a representative of weight $w$, put

$$
                       4t(4t-1)w<d^2 .                          \tag{1}
$$

If (1) holds, the logical unitary $\bar W P\bar W^\dagger$ is in
some finite level of the Clifford hierarchy.

**Proof.** Factor a weight-$w$ representative $P'$ into its single-site
factors. Write $X=WP'W^\dagger$ as the product of their conjugates
$F_i$. These factors commute with each other, though they may overlap
and need not preserve the code individually.

The union graph is a disjoint union of isolated vertices, paths
and cycles. In layer one the support of a single-site factor lies
in one vertex or two consecutive vertices. In each further layer
its containing interval can grow by at most one vertex at each
end. On a cycle we permit the entire cycle as an interval. Thus
each $F_i$ is supported in a connected interval $I_i$ of at most
$2t$ vertices. Use the containing intervals throughout, even if the
actual supports are disconnected.

Let $G$ be the induced subgraph on $\bigcup_i I_i$, with at most
$2tw$ vertices. Choose a set $J$ of vertices whose removal leaves
components of size below $d$. A component of size $h<d$ needs no
removal. On a path of size $h\ge d$ remove every $d$-th vertex.
On a cycle of size $h\ge d$, remove the vertices numbered
$1,1+d,1+2d,\ldots$ up to $h$ in cyclic order. The gaps have at
most $d-1$ remaining vertices, including the wraparound gap.
The count in each large component is at most
$\lceil h/d\rceil\le 2h/d$. Consequently

$$
 |J|\le\frac{4tw}{d},\qquad
 E=\bigcup_{i:\ I_i\cap J\ne\varnothing} I_i,\qquad
 |E|\le(4t-1)|J|<d .
$$

Indeed, intervals of length at most $2t$ containing a fixed vertex
are contained in its graph ball of radius $2t-1$, which has at
most $4t-1$ vertices in a graph of maximum degree two.

For each logical Pauli $Q$ choose a representative $Q'$ avoiding
$E$. In $[X,Q']$ all $F_i$ whose intervals meet $J$ cancel. They
commute with $Q'$ and with all other $F_i$. Each remaining interval
lies within a single component of $G-J$. The commutator therefore
factors over these disjoint components, with all other wires acting
trivially, since $Q'$ is a tensor product of Paulis. All components
have size below $d$. If there are $m$ components, the transversal
test gives $[\bar X,Q]\in\mathcal C_{m+1}$ for every $Q$. Hence
$\bar X\in\mathcal C_{m+2}$, proving the lemma. $\square$

The level can also be bounded independently of the total number of
wires when $w/d$ and $t$ are bounded. Greedily merge components
whenever two have combined size below $d$. At termination at most
one merged region has size below $d/2$, so the number of regions
is at most $1+4tw/d$. This optional improvement uses the fact that
merged regions need not be connected.

## A smaller constant for three layers

The following refinement is used for the one-qubit ceiling. Suppose a code-preserving word consists of at most three matching layers, each using one of two fixed matchings, with optional permutations before and after the whole circuit. Within a matching, one-site factors and missing edges are allowed. If $d\ge97$ and $w\le2d$, the same finite-level conclusion holds for $\bar W P\bar W^\dagger$.

Combine consecutive layers of the same matching and pad by identity layers if necessary. In time order the matchings are now $A,B,A$, renaming the two if needed. Partition wires into cells consisting of the pairs of $A$ and its unmatched singleton sites. Contract these cells. The edges of $B$ between distinct cells give a graph of maximum degree two, including possible parallel edges. A single input factor reaches only its own cell and the at most two adjacent cells, hence at most six wires. Initial and final permutations merely relabel the input factors and the output cells used in the proof.

Put $b=\lfloor(d-1)/2\rfloor\ge48$. Partition each component into groups of at most $b$ consecutive cells. On a path take boundaries every $b$ cells with a uniformly random offset. On a cycle of length $l>b$ choose $\lceil l/b\rceil$ nonempty consecutive groups of size at most $b$ and rotate the boundaries uniformly. Shorter cycles need no cuts. The probability of a cut on any adjacency is at most
$
             \frac1b+\frac1{b+1}<\frac2b .
$
Indeed on the long cycle this probability is $\lceil l/b\rceil/l$. Each group has at most $2b<d$ wires. A factor reaches more than one group only if a cut occurs on one of the at most two adjacencies at its starting cell.

Let $E$ be the union of the output footprints of factors crossing groups. By the union bound and linearity of expectation,
$
          \mathbb E|E|< 6w\cdot 4/b\ \le\ 48d/b\ \le\ d .
$
Choose a partition giving $|E|<d$. Clean a representative of any test Pauli $Q$ off $E$. As before, the crossing factors commute with that representative and with all other factors, so they cancel from the commutator. All remaining factors act within individual groups of size below $d$. The transversal test for the commutator gives the desired finite-level conclusion. Neither the two matchings nor the outer permutations need individually preserve the code.

## 4. Single-qubit axes

A single-qubit unitary is called semi-Clifford here if it sends
at least one Pauli axis to a Pauli axis, allowing signs. A unitary
sending two distinct axes to axes is Clifford, since conjugation
acts by an orientation-preserving orthogonal matrix. Thus a
non-Clifford semi-Clifford has a unique input axis and a unique
output axis.

We recall the one-qubit part of the
[semi-Clifford theorem of Zeng, Chen and Chuang](https://arxiv.org/abs/0712.2084)
with its elementary proof. A traceless Hermitian unitary is
$H_v=v_x X+v_y Y+v_z Z$ for a real unit vector $v$.
Conjugation by $H_v$ on the axes is the matrix
$2vv^\mathsf T-I$. If it sends some axis to an axis, then $v$ has
at most two nonzero entries. For an axis sent to itself up to sign,
$v$ is parallel or perpendicular to that axis. For an axis $e_i$
sent to a different axis $\pm e_j$, the relation
$2v_i v=e_i\pm e_j$ gives the assertion directly.

Every one-qubit unitary in a finite hierarchy level is semi-Clifford.
This holds for Paulis. Inductively, the images of the Pauli axes under
a unitary in the next level are traceless Hermitian unitaries in the
previous level. By the preceding paragraph each has a vector with at
most two nonzero entries. Two orthogonal such columns in three
dimensions suffice to force a coordinate axis among the three
columns. If neither is already an axis, their two-element supports
must coincide since intersection at just one entry prevents
orthogonality. The third column is then an axis. This proves the
induction and also gives the following test.

**Two-column test.** If the conjugates of two distinct Pauli axes
under a single-qubit unitary are each in some finite hierarchy
level, that unitary is semi-Clifford.

**Composition test.** Let $A,B$ be non-Clifford semi-Clifford
single-qubit actions, with input and output axes $i(A),o(A)$ and
$i(B),o(B)$. If $AB$ is semi-Clifford, then $o(B)=i(A)$.
Indeed, suppose those axes differ. The image of $i(B)$ under $A B$
is not an axis. Each of the other two axes is sent by $B$ to a
combination with both coefficients nonzero of the two axes
perpendicular to $o(B)$. One of those is $i(A)$ and the other is
perpendicular to $i(A)$. The action of $A$ gives a nonzero
component on $o(A)$ and a nonzero vector in its orthogonal plane.
That cannot be an axis either. This proves the test.

## 5. Proof of the theorem

In the two-light-axis case of §2, take any two members $A,B$ of
the physical library. They may be equal. The graph formed by their
two matchings has maximum degree two, regardless of the other
members. Every word of length at most three in these two members
admits the alternating representation of the [three-layer refinement](#a-smaller-constant-for-three-layers).
Apply that result to both $P_1$ and $P_2$. The two-column
test proves that each of these short words is semi-Clifford.
No closure of a Clifford-hierarchy level under products is assumed.

If every generator is a logical Clifford we are done. Otherwise
choose a generator with non-Clifford action $A$, using logical
notation for the rest of the proof. Since $A^2$ is semi-Clifford,
the composition test forces $i(A)=o(A)=Z_*$ for some Pauli axis
$Z_*$. Any other non-Clifford generator $B$ satisfies the same
identity for its own axis, and $AB$ forces that axis to be $Z_*$.
If $C$ is any Clifford generator, $CA$ is non-Clifford and has
input axis $Z_*$ and output axis $C(Z_*)$. Since $A(CA)$ is
semi-Clifford, the composition test forces $C(Z_*)=Z_*$.
Thus every generator preserves $Z_*$ up to sign. The projective
Clifford group is finite and the group preserving a given
unoriented axis is closed and proper. Neither is dense. $\square$

The proof uses only single generators, squares, two-letter products,
and the palindromes $ACA$. More generally (1) works at any specified
depth $t$ in any graph of maximum degree two, so any *fixed* length
in a pair of matchings is covered eventually when $w/d$ is bounded
and $d\to\infty$. This is not a bound uniform in unbounded length
at a fixed distance. The two-column test alone gives semi-Clifford
action. Membership of the word in a specified hierarchy level
would require more information. If (1) holds for **all** nontrivial Pauli classes, the separator
lemma instead gives that stronger finite-level conclusion directly by
the hierarchy definition.

## 6. Comparison and limits

[Dua, Holmes, Gullans and Albert, Qubit CSS codes with Universal
Transversal Gates](https://arxiv.org/abs/2610.06730) allow a different
partition for each native layer. They give 110 finite codes, including
35 whose recorded native width is two. In their catalogue the largest
distance at width two is eight [§IV E and Table I](https://arxiv.org/pdf/2610.06730#page=8).
Their $[[37,1,7]]$ and $[[59,1,9]]$ examples in the
[catalogue](https://arxiv.org/pdf/2610.06730#page=9) have width
three. They discuss scaling to bounded width and the possibility of
high-rate codes with such gates. The theorem above concerns exactly
one free logical qubit and native width at most two. It leaves their
broader scaling question about high-rate families and larger widths
open.

[Webster et al.](https://doi.org/10.1103/PhysRevResearch.4.013092)
and [the earlier width argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/12112)
use asymmetric weights or disjointness. Here the additional step is
to cut the part of a two-matching graph reached by one short logical
representative, then apply the one-qubit composition test to
specific short words. This step applies even to balanced logical
weights and bounded disjointness. The transversal hierarchy argument
itself and the single-qubit hierarchy classification are prior results.
[Lu and Liu](https://arxiv.org/abs/2612.02000) distinguish finiteness
of the shallow logical image from density of its generated group.
The conclusion here concerns the latter.

[Shi's growing-register submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/11041)
and the [universal nested construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/12123)
have growing logical width. The new result gives a restricted
one-qubit obstruction compatible with those constructions. A
forward support bound of two by itself allows a matching layer
followed by a wire permutation. Three such factors can have a
degree-three interaction graph after moving the permutations to
one side. The general spread-two case of the palindrome step and
the fixed-width question for arbitrary bounded spread remain outside
the theorem.
