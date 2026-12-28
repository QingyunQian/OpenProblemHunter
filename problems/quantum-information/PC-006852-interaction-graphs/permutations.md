# When a matching may be followed by a wire permutation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This supplement to the [one-qubit theorem](proof.md) considers
arbitrary physical unitaries of forward influence at most two on
an $[[n,1,d]]$ qubit stabilizer subspace code. The input bound
is on the support of the image of the whole one-wire matrix
algebra. Equivalently it bounds the image support of each
one-wire unitary, by the generic-axis argument in the
[expansion note](expansion.md).

## 1. An expander is required on three specific matchings

Write each generator as

$$
                 U=\pi_U D_U ,
$$

where $D_U$ is a layer of arbitrary disjoint one- and two-qubit gates
on a matching $M_U$ and $\pi_U$ is a wire permutation. Neither factor
is required to preserve the code on its own. Such a decomposition
follows from [the exact small case in #12112](https://github.com/OpenRSI-Foundation/physics-commons/issues/12112).
A proof is recalled below.

Assume $d\ge97$ and that the logical actions are dense in
$\mathrm{PU}(2)$. Then the following are necessary.

1. At least one generator is logically non-Clifford. All non-Clifford
   generators preserve the **same** unoriented Pauli axis $Z_*$.
   At least one logical Clifford generator moves that axis.
2. For **every** logical non-Clifford generator $A$ and **every**
   logical Clifford generator $C$ that moves $Z_*$, consider the
   physical graph

   $$
       G=M_A\ \cup\ M_C\ \cup\ \pi_C^{-1}(M_A).                 \tag{P1}
   $$

   Here $\pi^{-1}(M)$ pulls the endpoints of every edge of $M$
   back by $\pi^{-1}$. The graph has degree at most three. It must
   contain an induced subgraph on $m$ vertices, $d\le m\le16d$,
   with edge expansion at least $1/5120$.
   The same holds with $M_A$ replaced throughout by $\pi_A(M_A)$.
   These assertions apply to any of the specified decompositions.
3. In particular an axis-moving Clifford cannot itself be one matching
   layer, even if the non-Clifford generator includes an arbitrary
   permutation. It cannot be just a permutation with one-site gates,
   either. In any decomposition of such a $C$, the permutation
   $\pi_C$ cannot by itself preserve the code.

These are necessary conditions. They leave open the case of
entangling layers with sufficiently mixing permutations.

## 2. Proof

As in §2 of [the one-qubit theorem](proof.md), density gives two
independent logical Pauli classes of weight at most $2d$ each.
Any product of **two** generators is a two-matching circuit followed
by one permutation, since

$$
 U_1 U_2=\pi_1\pi_2
         (\pi_2^{-1}D_1\pi_2)D_2 .
$$

The [alternating-layer argument](proof.md#a-smaller-constant-for-three-layers) of [§3](proof.md#3-a-hierarchy-test-after-cleaning-a-separator)
works unchanged with an arbitrary initial permutation and an arbitrary
final permutation. The former relabels the single-site factors of
the initial Pauli. The latter relabels the graph, the containing
intervals, and the set to be cleaned from the final test Pauli.
Only the full word has to preserve the code. The two-column test
therefore applies to every generator, every square and every
two-letter product. As in [§5](proof.md#5-proof-of-the-theorem),
this forces the same invariant axis $Z_*$ for all non-Clifford
generators. Density excludes both a purely Clifford library and a
library entirely preserving $Z_*$. This proves item 1.

Take $A,C$ as in item 2. The logical action of $C A^\dagger$ is
non-Clifford semi-Clifford with input axis $Z_*$ and output axis
$C(Z_*)\ne Z_*$. By the composition test the word $A C A^\dagger$
is not semi-Clifford. Physically this word is

$$
  \pi_A\pi_C\,
   \big[(\pi_C^{-1}D_A\pi_C)\,D_C\,D_A^\dagger\big]\,
   \pi_A^{-1}.
$$

The middle three layers have interaction graph (P1).
Use the full forward cones of this circuit, with both the input and
output permutation relabelings taken into account. Each cone is
connected in the output relabeling of $G$ and has at most eight
vertices. At most eight cones pass through any vertex. Apply the
cut argument in [§§3–4 of the expansion note](expansion.md#3-cleaning-a-fragmented-graph)
to the two light axes. For each, their active cone union has size at
most $8\cdot 2d=16d$. If both unions could be split into components
of size below $d$ by removing fewer than $d/64$ vertices from each,
both conjugates would be finite-level and the word would be
semi-Clifford. Thus at least one union needs $d/64$ or more vertices
removed. The recursive cut count in that note gives an induced
subgraph of expansion at least

$$
       \frac{1}{64\cdot16(1+\lfloor\log_2 16\rfloor)}
                  =\frac{1}{5120}.
$$

Undo the output graph relabeling. This argument identifies the specific word displayed above.
Applying the same proof to $A^\dagger$ uses its matching
$\pi_A(M_A)$ and proves the second assertion of item 2.

If $C$ itself is a matching, take $\pi_C=I$. If $C$ is a permutation
and one-site gates, take $M_C$ empty. In either case (P1) has degree
at most two. In the first case the first and last of the three middle matchings agree. In the second case the middle matching is empty, leaving two layers and one-site factors. The [three-layer refinement](proof.md#a-smaller-constant-for-three-layers) gives the
contradiction at $d\ge97$, independently of whether the
numerically small expansion bound would rule out such a graph.
Finally if $\pi_C$ by itself preserved the code, then $D_C$ would
also preserve it. We can enlarge the library by these two code
preserving gates of forward influence at most two. Its non-Clifford
axis is still $Z_*$ by item 1 and the presence of $A$. Neither new
member can move the axis, so their product cannot move it. This
proves item 3.

## 3. A count of private edges

Within the induced subgraph of item 2, each of the three matchings
in (P1) must supply at least

$$
                \frac{\lfloor d/2\rfloor}{5120}-2
$$

edges belonging to neither of the other two. Indeed, remove all
edges supplied only by that matching. The graph of the other two
matchings consists of paths, cycles and isolated vertices. There
is a set of exactly $\lfloor m/2\rfloor$ vertices with at most two
crossing edges in this remaining graph. Take whole components in
any order and a consecutive segment in the last one as needed.
Putting back the removed edges can increase the cut by no more than
their number, giving the bound by expansion.

In particular the wire permutation $\pi_C$ must move at least this
many vertices. Each private edge of $\pi_C^{-1}(M_A)$ has at least
one moved endpoint, and these edges are disjoint. One may absorb
all two-site factors that are products or products followed by
SWAP into one-site gates and the final permutation. The same private
edge bound then requires linearly many remaining two-site factors
in each of $A,C$ as $d$ tends to infinity.

## 4. Why the physical decomposition suffices

For completeness we recall the reasoning from #12112.
The commuting factors $\mathcal A_i=U\mathcal M_iU^\dagger$ generate
the full matrix algebra. On an output qubit $v$ consider for each
$\mathcal A_i$ the unital star algebra generated by all coefficients
in an operator-basis expansion on the other outputs. These coefficient
algebras together generate the full algebra on $v$. If two inputs
meet only at $v$, their coefficient algebras commute. Indeed expand
their commutator in tensor products of bases on their disjoint
remaining supports.

Any nonscalar such star algebra on a qubit is either diagonal in
some basis or full. A nonscalar Hermitian element gives two spectral
projections, and an off-diagonal element would then yield the remaining
matrix units. If one input gives a full algebra at $v$, every other
input touching $v$ must overlap it elsewhere too. If none gives
a full algebra, two diagonal algebras must be noncommuting, so those
two inputs must share a second site. Any other input touching $v$
must touch that second site, or its coefficients would commute
with both algebras and be scalar. As the forward bound is two,
all nonsingleton supports meeting $v$ thus coincide, and a singleton
support cannot meet a distinct support.

The inputs therefore split into groups over disjoint output
singletons and pairs. Each group has at most as many inputs as
outputs by matrix dimension. Equality of the total numbers forces
componentwise equality. After matching inputs to outputs within
each group, the induced matrix algebra isomorphism on the group
is implemented by a unitary on that singleton or pair. For example,
map the matrix units to the matrix units of the image orthonormal
basis with the corresponding phases. Removing the resulting product
and the wire permutation leaves a scalar because all input algebras
are fixed pointwise. This gives the stated decomposition.
