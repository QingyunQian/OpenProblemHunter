# The Tanner block and its infinite family

The candidate is a connected $[[128,32,4]]$ CSS block. Its two check
matrices have rank 48 each. The largest check weight and the largest
combined qubit degree are both 12. The block admits a schedule with
12 CNOT layers per check type and an explicit decoder for every single
Pauli fault in the extraction and terminal readout experiment below.

The infinite family uses the labelled four-grid quantum Tanner construction
of [Zhu, Lin, Zheng and Wang, §3.1](https://arxiv.org/pdf/2612.26879v1#page=7).
We use their [Lemma 3.3 and Proposition 3.4](https://arxiv.org/pdf/2612.26879v1#page=10)
for the local-code existence and distance estimates. We change their group
tower and choose the list length by a finite search at each level. The
fast encoder and decoder guarantees in that paper concern a different
choice of groups and parameters.

## A single rule for the entire sequence

Let $E_{12}$ be the $3$ by $3$ matrix unit and put
$$
\Gamma=\{M\in\mathrm{SL}_3(\mathbb Z):
   M\bmod 4\in\{I,I+2E_{12}\}\},\qquad
G_s=\Gamma\bmod 2^s,\qquad s=2,3,\ldots .
$$
Here $\Gamma$ has finite index because the two residues form a subgroup
of the finite image modulo four. The groups grow without bound since the
image of $I+2E_{12}$ has order $2^{s-1}$. Their orders increase strictly
under the natural projections, whose kernels contain the nonidentity
element $I+2^{s-1}E_{12}$ when reducing from level $s$ to $s-1$ for $s>2$.
To generate $G_s$ as a finite set, close the elementary matrices
$I\pm E_{ij}$, $i\ne j$, under multiplication modulo $2^s$ and retain
the elements satisfying the condition modulo four. Integer elementary
row reduction generates $\mathrm{SL}_3(\mathbb Z)$ by these matrices,
so this procedure gives the image exactly.

For each $s$, try $\Delta=8,16,24,\ldots$ in order and put $r=\Delta/4$.
Index the labels in packets of eight. In each packet use local addresses
$i=x+2y+4z$ with $x,y,z\in\mathbb F_2$ and the same fixed-point-free
involution
$$
 \bar i=(x+y)+2y+4(z+1),
$$
where the two sums inside the bit positions are over $\mathbb F_2$.
Write $\sigma$ for the resulting permutation of all labels.

* Order the group elements lexicographically by the nine row-major
  residues in $[0,2^s-1]$. Try lists $(h_i)_{i<\Delta}$ in lexicographic
  order with $h_{\bar i}=h_i^{-1}$. Repetitions and the identity are
  allowed. Use this list for both left and right multiplication.
* For each list try ordered pairs of binary $r$ by $\Delta$ matrices
  $F,J$ in lexicographic product order, using the following order on each
  matrix. Expand each row in the basis of Boolean monomials
  $1,x,y,z,xy,xz,yz,xyz$ on each packet, extended by zero off that packet,
  with packets in increasing order. Sort the rows lexicographically by
  their increasing lists of nonzero coefficient indices. Rank matrices
  first by the total number of nonzero coefficients, then by their
  ordered lists of row supports in this basis. This favors sparse
  descriptions, with every row space still available.
* Require
  $\operatorname{rank}\binom{F}{F\sigma}=\operatorname{rank}\binom{J}{J\sigma}=2r$
  for the vertically stacked matrices. Put
  $C_L=\operatorname{row}(F)$ and $C_R=\ker J$.

For binary codes $C,D$ of length $\Delta$, let $m(P)$ be the fewest
nonzero columns of $U$ plus nonzero rows of $V$ over all decompositions
$P=U+V$ with columns of $U$ in $C$ and rows of $V$ in $D$. Define
$$
 \rho(C,D)=\min_{P\ne0\ \mathrm{decomposable}}
       \frac{\mathrm{wt}(P)}{\Delta m(P)},\qquad
 \rho=\min\{\rho(C_L,C_R),\rho(C_L^\perp,C_R^\perp)\}.
$$
This is exactly the product-expansion parameter of their Eq. (8).
Both local pairs have nonzero codes. Since $m(P)\le2\Delta$, one has
$\rho\ge 1/(2\Delta^2)$. A single nonzero codeword on one line gives
$\rho\le1$. Let $\lambda$ be the operator norm of the normalized
left walk on mean-zero functions. Inversion identifies the right walk
with the left walk, using inverse symmetry. Accept the first triple of
list and matrices that passes the rank tests and
$$
 \lambda\le\frac{\rho^2}{2(\rho+4)}. \tag{1}
$$
These tests involve finite objects only. The minimum for $\rho$ can be
computed by exhaustive enumeration. The symmetric rational walk permits
exact comparison with the rational bound in (1), for example by testing
positive semidefiniteness of both $t I\pm (M-\mathbf1\mathbf1^T/|G_s|)$
at that bound $t$, where $M$ is the normalized walk. Disconnected lists
cannot pass (1). This search is a mathematical generating rule and can
be expensive.

## Stabilizer matrices

Use one data qubit for each $(i,j,g)$ with $g\in G_s$ and
$0\le i,j<\Delta$. There are $N=\Delta^2 |G_s|$ qubits. Its grid of
type $(u,v)\in\{0,1\}^2$ is at address $h_i^u g h_j^v$, with local
coordinates $(\sigma^u i,\sigma^v j)$. Each type partitions the qubits
into square grids. At each grid of types $00,11$ place X generators
from the tensor product of bases of $C_L,C_R$. At types $10,01$ place
Z generators using $C_L^\perp,C_R^\perp$. Use the rows of $F,J$ for
their row spaces. For their kernels, scan vectors by increasing Hamming
weight and then lexicographic support, retaining each independent vector
in the kernel. The orthogonal local pairings along every shared line
give commutation. Repeated labels distinguish separate lines even when
their group elements coincide.

## Why the search terminates with uniform parameters

The finite-index subgroup $\Gamma$ is a lattice in
$\mathrm{SL}_3(\mathbb R)$ and has Kazhdan property (T)
([Breuillard, PCMI notes, Theorem 0.9](https://www.math.utah.edu/pcmi12/lecture_notes/breuillard.pdf#page=12)).
Take a finite symmetric generating list of $b$ elements with Kazhdan
constant $\kappa>0$. In the action on mean-zero functions of $G_s$ there
are no nonzero invariant vectors by transitivity. For any unit vector
at least one generator thus gives squared displacement at least
$\kappa^2$. The quadratic form of $I-M$ for the projected generating walk
is half the average squared displacement, at least $\kappa^2/(2b)$.
Making the walk lazy removes negative spectrum. Any prescribed positive
upper bound on its mean-zero norm can therefore be achieved, uniformly
in $s$, by a fixed walk power. This is the quotient-walk argument in
[Zhu et al., Appendix B.1](https://arxiv.org/pdf/2612.26879v1#page=28).

Apply Lemma 3.3 at $R=1/4$. For all sufficiently large multiples of eight
there is a common $\rho_0>0$ for which some $F,J$ of the specified size
pass both rank tests and both product expansion tests with parameter
$\rho_0$. This works for any fixed-point-free label involution at that
length. Take the preceding lazy power with mean-zero norm at most
$\rho_0^2/[2(\rho_0+4)]$. Its step sequences form a list of fixed size.
Append the inverse list, repeat the resulting pairs enough times to
reach a sufficiently large multiple of eight, and index the pairs by
the orbits of $\sigma$. None of these operations changes the walk.
This gives a single size $\Delta_*$ at which all levels have an admissible
choice. Hence the selected $\Delta$ always satisfies $8\le\Delta\le\Delta_*$.

Counting generators gives $K/N\ge 1-4r(\Delta-r)/\Delta^2=1/4$. Each
generator has weight at most $\Delta^2$ and each qubit has degree at
most $4r(\Delta-r)$. Proposition 3.4, including its
[repeated-label justification in Appendix A](https://arxiv.org/pdf/2612.26879v1#page=27),
and (1) give
$$
 \frac dN\ge
 \frac{\rho}{2\Delta}
 \frac{\rho^2-(\rho+4)\lambda}{\rho+2/\Delta}
 \ge \frac{\rho^3}{4\Delta(\rho+2/\Delta)}.
$$
With $\rho\ge 1/(2\Delta_*^2)$ this is uniformly positive. Thus the
selected sequence has positive asymptotic rate and relative distance and
uniformly bounded check weight and degree. This proof gives no practical
upper bound on $\Delta_*$.

## First nontrivial quotient

At $s=2$ the group is $C_2$ ordered as $I,I+2E_{12}$. All elements are
self-inverse. At $\Delta=8$ the nonconstant eigenvalue is the signed
imbalance of the list divided by eight. A nonzero imbalance gives norm
at least $1/4$, while the right side of (1) is at most $1/10$.
Hence the first feasible list is the first balanced list respecting the
involution, namely $00110011$. Its norm vanishes. This certifies (1)
using the elementary positive product-expansion bound.

The cheapest local description has one monomial per row. The constant
monomial is fixed by $\sigma$, and the span of $x,y$ is invariant, so
neither can give the required doubled rank. The first admissible pair
of monomials is $x,z$, since $x,z,x+y,z+1$ are independent. Thus
$F=J$ has rows $x,z$, and the local codes are $A=\langle x,z\rangle$
and $B=A^\perp$. Every condition is checked at this same level. The
small quotient and its zero walk norm do not by themselves predict
the performance of subsequent levels.

With data index $64g+8i+j$, the matrices have 48 independent rows of each
type. The combined check-weight histogram is $4:32,8:48,12:16$, and the
qubit-degree histogram is $3:16,4:48,5:8,6:8,7:40,12:8$. All 128 data
vertices lie in one connected component of the check incidence graph.
The all-ones vector belongs to each row space, excluding odd-weight pure
normalizers. For each sector, every pair of equal syndrome columns is
tested to give a stabilizer. The respective weight-four logical X and Z
supports $\{0,1,4,5\}$ and $\{0,8,32,40\}$ have zero opposite syndrome
and are outside their own row spaces. Thus $d_X=d_Z=4$, which also
certifies the CSS distance.

## Circuit and decoder certificate

The [instance](tanner128.json) lists zero-based data supports in `HX,HZ`.
Each entry of `x_layers,z_layers` gives the pairs
`[auxiliary row number, data index]` in a simultaneous CNOT layer. The
order is fixed by [the verifier](verify_tanner128.py). It assigns four
colors to the weight-four local vectors, three colors to the low-weight
dual vectors and combines their colors as $c_4+4c_3$. The color classes
are lifted to the two group addresses. The verifier checks every layer
for disjointness and compares the resulting generator multisets directly
with the four-grid construction. There are 352 CNOTs in each sector.

For X extraction prepare the 48 auxiliaries in the plus state, use them
as controls and measure them in X. For Z extraction use zeros as targets
and measure them in Z. The auxiliaries can be reused. With a unit layer
each for preparation and measurement the two sequential extractions take
28 layers on 176 allocated qubits, giving 4,928 qubit-layers before any
separate input, terminal readout or interblock operations. The schedule
assumes unrestricted pair connectivity.

Here is the precise single-fault check. For each sector collect zero,
every singleton data support and every suffix of each check in its CNOT
time order. For an X-check auxiliary, an X component propagates to the
remaining data targets. A two-qubit gate fault can toggle the data qubit
of that gate as well, producing either the inclusive or the exclusive
suffix. A Z component on a data wire can propagate to an X auxiliary
as Z, which does not propagate onward. The dual argument applies in Z
extraction. Thus a single Pauli fault on preparation, a gate, an idle
wire or measurement gives a data error in the stated set in each
sector. Earlier data errors passing through later extraction circuits
create no new data errors. This reasoning concerns the final data
support and makes no assumption of correct intermediate syndrome reports.

For each sector there are 433 distinct candidate errors in 321 syndrome
classes. The verifier checks that any two candidates of equal opposite
syndrome differ by a same-type stabilizer. In `x_corrections` and
`z_corrections`, keys encode the opposite syndrome in decimal, with row
zero the least significant bit. Values give a minimum-weight candidate
in the class. Such a table corrects the terminal data errors given a
clean final syndrome. In a destructive uniform Z readout, multiplying
the raw bits by `HZ` supplies the X-error syndrome directly, including
any single output bit flip. Apply the X correction to the bits and take
the logical parities. Uniform X readout works dually. For this readout
test no additional noiseless syndrome gate is needed. This certificate
does not claim a repeated noisy-recovery threshold or a universal gate
implementation.

## Selection history and reproduction

The construction is exploratory. A one-address calculation helped choose
the affine involution and local linear forms. The CNOT ordering was found
by trying local basis permutations on that grid, then checking their
lifts on the balanced two-address lists. The fixed rule above selects
the first balanced list. The one-address calculation is outside the
sequence $s\ge2$ and is excluded from its benchmarks. The rule specifies
every level without exceptions. The preliminary checks were exploratory,
so the resulting parameters and schedule should be held fixed in any
subsequent comparison.

On a remote CPU with Python 3.10 or later the following command rebuilds
the block, verifies the circuit and checks the full distributed instance.

```sh
python3 verify_tanner128.py --check tanner128.json
```
