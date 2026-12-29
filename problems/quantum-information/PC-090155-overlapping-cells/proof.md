# A square-root distance bound with overlapping pair systems

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This gives a partial answer to [PC-90155](https://github.com/OpenRSI-Foundation/physics-commons/issues/1806). Use binary supports, qubits, $k>0$, and CSS generating lists of weight at most four. The distance is the ordinary minimum Pauli distance. In a CSS code a minimum logical can be taken pure.

## 1. A test on one side

First assume there are no nonzero X stabilizers of weight one or two. The optional preprocessing below achieves this. Write $U,W$ for the X and Z stabilizer spaces. To a physical site $v$ associate its evaluation $B_v\in W^*$ on Z supports. Add a formal site $0$ with $B_0=0$, never present in any row. We may assume $d>4$, so all these points are distinct.

For a nonzero $t\in W^*$ collect **all** unordered pairs of different points with $B_v+B_w=t$. Call the physical parts of these pairs the cells of $t$. They are disjoint within each $t$, with size one or two. Their union is the support of $t$ in the following test. Any two cells of $t$ sum to an X stabilizer by distance. A Z row activates $t$ if it is odd on one, hence every, cell. Some generator activates it, so there are at most four cells.

Choose any set of directions $t$ with at least three cells each. Join each pair of points in the chosen cells, including the edges to 0. Replace each connected component by one X parity coordinate, omitting the entire component of 0. Keep the untouched sites. Denote the map by $\pi$. A family is linear if distinct members meet in at most one site.

**Theorem.** The following two conditions suffice for $d^2=O(n)$ with an absolute constant.

1. In the graph on chosen directions joining two when their physical supports intersect in at least two sites, every vertex has degree at most one.
2. The space $\pi U$ has a linear generating family of distinct nonzero images of original X stabilizers of weight at most four.

There is **no bound** on the number or arrangement of one-site intersections. Both the number and size of connected sets of overlapping supports can grow. The opposite Z overlaps are unrestricted. X and Z may be exchanged. The [examples](family.md) require overlaps in both orientations.

One relaxation of condition 1 will be useful. Partition the directions into groups of one or two. Require each given Z row to activate directions in at most one group. For a two-direction group with all three nonzero patterns present, require that each of its two supports share at most one physical site with the support of each outside direction. These conditions also suffice. Indeed condition 1 gives this partition by taking the components, since activating two directions of at least three cells in a row of weight four requires at least two common sites. In particular, if each Z row activates at most one chosen direction, the support-intersection condition can be omitted altogether.

**Preprocessing.** Delete sites fixed by X singletons. Among remaining sites with equal nonzero $B_v$, replace each class by one X parity bit and keep the common Z bit. All pair differences in a class are X stabilizers, so the rank lost in X equals the number of removed coordinates. This preserves commutation and $k$. Classes have size at most four since some original Z row contains the whole class. X logicals lift by representatives and Z logicals by duplication, preserving nontriviality by the kernel description. Thus $d_{\rm old}\le4d_{\rm new}$. The new Z evaluations are nonzero and distinct. Check weights have not increased. The test can be made after this step. Whenever a distance in a reduction is below a fixed constant, the preceding comparisons already give the claimed bound.

We use the earlier [disjoint-block theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/12726) in its [strengthened form](https://github.com/QingyunQian/OpenProblemHunter/blob/4a75affeb414facee979815df15aa22058b5bb1b/problems/quantum-information/PC-090155-pair-blocks/extension.md). It gives the square-root bound under condition 2 for disjoint blocks with at least three cells of size one or two whose pair unions are X stabilizers. It permits arbitrary intersections of a chosen preimage with a block. The task here is to reduce to that theorem while restoring weight four on **both** sides.

## 2. Simultaneous contraction

Reserve every chosen direction whose support meets no other chosen support for the last step. Work only with the remaining directions. Removing a reserved direction cannot separate a pair with a joint activation, and every nonreserved direction still meets another one. Discard vacant groups.

Split each given Z generator into disjoint minimal dependencies of the X columns. Each part lies in $W$ by distance. Keep distinct parts. A split keeps the activation pattern on a single part, since a nonzero pattern costs at least three sites. A zero pattern cannot split into two equal nonzero ones for the same reason. Thus the group requirements persist. Each site occurs in at most 40 of the resulting rows. To enumerate minimal dependencies through a fixed site, repeatedly take the first violated check and branch on adding another site of that check. Any target minimal dependency can be followed until reached, giving at most $1+3+9+27$ nodes. The same bound holds for **all** X stabilizers of weight at most four, as they are minimal in the absence of X stabilizers of weight at most two.

Let $J$ be the span of the nonreserved cell indicators. Change the two spaces to
$$
                 U+J,\qquad W'=W\cap J^\perp .
$$
Within a group the functionals are independent, since two distinct nonzero binary functionals are independent. Across groups the patterns on generators are disjoint. Therefore all the chosen nonreserved functionals are independent. The drop in Z rank is their number. The increase in X rank is the same since cells of one direction agree modulo $U$ and the distinct directions are independent. Thus $k$ is unchanged.

Take pivot Z rows giving a basis of the patterns in each group. A Z logical for the changed spaces is already an original logical, since any such vector in $W$ would be in $W'$. An X logical extends to an original logical by adding at most two cells in each group where it violates a pivot. Indeed the local pivot equations are invertible, and the additions cannot trivialize the logical as they are in $J$. The number of affected groups is at most 40 times its weight. This bounds original distance by 161 times changed distance.

Now contract the nonreserved cells, writing $\pi_0$ for this projection. On each connected component the edges span its even subspace, except that the component of 0 gives the full space on its physical sites. Thus $\ker\pi_0=J$. The Z vectors in $J^\perp$ are constant on each component and zero on the grounded component containing 0. Keeping their common values gives the dual pairing with $\pi_0$. The new X space is $\pi_0 U$ and the new Z space is the compressed $W'$. This preserves $k$ by rank. X logicals lift by representatives.

A generating list for $W'$ consists of

* all rows with zero pattern,
* differences joined by a tree within each class of identical nonzero pattern,
* in each group showing all three nonzero patterns, one sum of three representatives, one of each pattern.

These span because in a binary two-space the only relation among distinct nonzero vectors is their triple. The description works for dependent input rows. Each uncompressed sum has weight at most 12. Consequently **every component of more than 12 sites has zero Z incidence**. Its compressed singleton X commutes and must be a stabilizer, since otherwise it lifts via a representative and the pivot correction to an original logical of bounded weight. Equivalently we may assume $d>161$. Remove those fixed X factors. Z logicals now lift by duplication at cost at most 12 each. The resulting distance $d_0$ satisfies
$$
                         d\le 161\cdot12\,d_0 .
$$
All listed Z incidences in the contracted code are bounded by an absolute constant. Indeed each class uses rows activating a given cell, so has at most 80 members, each original incidence is bounded, and only bounded components remain. Restricting X labels off the deleted fixed factors preserves the required linearity, with empty labels omitted.

## 3. Differences have weight at most four

A zero-pattern row only shrinks. For a class of nonzero pattern choose one activated direction $t$. Its rows select one site per cell of $t$ with at most $4-r_t$ extra sites, where $r_t$ is the number of cells. Before the other identifications a difference costs at most the Hamming distance of the binary choices in the two-site cells plus the symmetric difference size of the extras. Further contractions can only decrease this count for a vector constant on the final components.

The only risk is three pairs, two complementary choices and two distinct exterior sites. Connect rows with equal choices first. On the distinct strings all edges except complementary pairs have cost at most four, and the graph is connected for three or more strings since only a matching is excluded. If exactly two complementary strings occur, even their connecting difference cannot cost five here. Equality would require all three pairs to survive separately as components of size two, and both exterior sites as separate singleton components. But $t$ is nonreserved. A cell of a different direction meets a pair and cannot coincide with it. The further identification or grounding strictly decreases the cost. This proves the claim.

The remaining triple sums can have weight **six**. We analyze them in [the local lemma](triples.md).
