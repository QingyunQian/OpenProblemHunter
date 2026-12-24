# A finite local test with nonuniform data

## Setting and statement

Use the split semisimple, complex-linear block coordinates of Delcamp and Kjær. Reflect the picture horizontally so the two directions of propagation are east and north. Thus incoming edges are west and south. Faces are the regions between the bonds. The same data at a given lattice location are used in **all** patches containing that location. Equality means equality of the actual open-boundary amplitudes at each placement, including their scales, for every choice of physical indices. We work on the full square lattice, or wherever the specified test patches and their neighbors are available. There is no assertion of recovery at an edge that cannot be tested from both sides.

A face $`f`$ has a finite nonempty simple-label set $`L_f`$. A directed edge $`e`$ separating two faces has a space

```math
V_e=\bigoplus_{r,t} V_e(r,t)
```

indexed by their labels in a fixed geometric order. Every block has finite dimension, possibly zero. A matched product of adjacent legs means retaining exactly the summands where the shared region has the same label. Use the natural inclusions into ordinary tensor products, including for the dual spaces. Write $`I_z`$ for the matched product on west and south at a vertex $`z`$, and $`O_z`$ for that on north and east. In the order SW, NW, SE, NE of face labels $`l,u,w,r`$, the tensor $`T_z^i:I_z\to O_z`$ has blocks

```math
V_W(l,u)\otimes V_S(l,w)\longrightarrow V_N(u,r)\otimes V_E(w,r).
```

Thus the two outside labels $`u,w`$ are preserved. The notation suppresses $`z`$ on its legs. This permits different categories at every face and different bond dimensions at every edge. A boundary vector $`v_e`$ is used when the edge enters a patch, and a covector $`\phi_e`$ when it exits. Tensor them along the boundary with matching face labels, summing a label just once where it is shared. All pairings below are bilinear, with duals, not sesquilinear.

For two such systems A and B assume the following at each placement.

1. In both systems every edge block matrix has no zero row or column, and both boundary data are nonzero in every nonzero block.
2. On A the vectors $`P_z^i=T_z^i(v_W\mathbin{\odot}v_S)`$ span $`O_z`$ and the covectors $`D_z^i=(\phi_N\mathbin{\odot}\phi_E)T_z^i`$ span $`I_z^*`$. Here $`\odot`$ means matched product.
3. $`\dim O_z^B\le\dim O_z^A`$ and $`\dim I_z^B\le\dim I_z^A`$. Alternatively omit these inequalities if both systems already satisfy condition 2.

**Theorem.** Equality on all finite shapes is equivalent to equality on all translates of the following tests, and equivalent to a boundary-preserving equivalence of the data.

* One site and both two-site dominoes.
* A site with its two immediate successors and a site with its two immediate predecessors.
* A $`2\times2`$ square.
* A $`3\times3`$ square with SW and NE removed in our coordinates.

These are connected skew Young shapes after undoing the reflection. In particular the last is $`(3,3,2)/(1)`$. The equivalence is a bijection $`\sigma_f:L_f^A\to L_f^B`$ at each face and a single invertible $`Q_e`$ on each edge taking each A block to its correspondingly relabeled B block. It takes $`v^A_e`$ to $`v^B_e`$ and pulls $`\phi_e^B`$ back to $`\phi_e^A`$. At every site and index,

```math
(Q_N\odot Q_E)T_z^{A,i}=T_z^{B,i}(Q_W\odot Q_S).
```

In fixed split coordinates all these maps are unique. No comparison of a tensor with any translate of itself will be used.

## 1. Preparing and testing an edge

Close one of the two outgoing factors of $`P_z^i`$ with its boundary covector. The resulting vectors on the other edge span that entire edge space. Indeed any vector in one block can be tensored with a vector of a compatible block on the closed leg pairing to one, by no missing row or column and full support. Now use the span hypothesis. The dual statement holds on either incoming edge by feeding the other boundary vector into $`D_z^i`$. Call these families $`p_e^i`$ at the tail and $`d_e^j`$ at the head.

In the shape with two successors, flatten the center index against both successors. Its entries are precisely

```math
(d_N^j\otimes d_E^k) P_z^i .
```

The two successors share just the matching face on the two legs, whose label is already matched in $`P`$. The pairing therefore has rank $`\dim O_z^A`$. On B it factors through the span of the B preparations in $`O_z^B`$, forcing the same dimension and cyclicity. The two-predecessor shape gives cocyclicity on B and equality of input dimensions. This local argument is the counterpart of the rank argument in Lemma 3.21 of the source.

A domino has entries $`d_e^j p_e^i`$. Since both sides now have both spans, equality gives the unique isomorphism

```math
Q_e p_e^{A,i}=p_e^{B,i},\qquad d_e^{B,j}Q_e=d_e^{A,j}.
```

Indeed, pair any relation among the preparations with the opposite tests, in either direction. The one-site data are $`\phi_e p_e^i`$ or $`d_e^j v_e`$ as appropriate, so this same isomorphism preserves both boundary data.

## 2. Recovering the region labels

Use the two-successor equality again with the domino maps. The tests span the **ordinary** product dual because their physical indices are independent. We get the equality as ordinary tensor vectors

```math
(Q_N\otimes Q_E)P_z^{A,i}=P_z^{B,i}.
```

Likewise $`D_z^{B,i}(Q_W\otimes Q_S)=D_z^{A,i}`$ on ordinary products, with the covectors extended by zero on mismatches. In particular the outgoing matched subspace is mapped onto its counterpart. On the incoming side the same is true for the dual matched spaces under the transposed maps.

The following elementary observation is useful. Suppose $`U=\bigoplus_r U_r`$, $`V=\bigoplus_r V_r`$ with all summands nonzero. If an invertible product map carries $`\bigoplus_r U_r\otimes V_r`$ onto a corresponding matched space, it permutes the summands of both factors in the same way. A nonzero pure tensor in the matched space must have both factors in single summands of the same index, by inspecting the off-diagonal components. Hold one factor fixed in a summand and vary the other, then reverse. Applying this also to the inverse proves bijectivity and equality of the summand images. The dual version yields the same assertion on the primal factors by inverse transpose.

Apply this with the labels of the shared face, grouping over the other face of each edge. Every group is nonzero by hypothesis. Each face $`f`$ now has one proposed bijection $`\alpha_f`$ from its SW vertex's outgoing legs and another $`\beta_f`$ from its NE vertex's incoming legs. Since every edge is outgoing at one end and incoming at the other, its map carries both group decompositions to the proposed ones and hence carries their intersections, the individual blocks. It remains essential to check that the two prescriptions on each face agree.

## 3. Square test and mixed corners

In the square around $`f`$, the SW site prepares its two legs and the NE site tests its two. Each remaining site has one internal incoming leg and one internal outgoing leg. Close the other input and output by their boundary data. The resulting transfer $`K^i`$ preserves the label of $`f`$ because this is one of the outside labels of that vertex. Denote its restriction to the incident group of label $`r`$ by $`K_r^i`$. For **every** $`r`$ this family is nonzero. In fact applying it to the group component of the open leg's boundary vector gives the same group component of the single-edge preparation on the exiting edge, and those preparations span.

Fix a label $`r`$ of A. The SW and NE physical indices, by taking independent linear combinations, allow arbitrary matched preparations and dual tests supported on that label. In B the same combinations carry labels $`\alpha_f(r)`$ and $`\beta_f(r)`$ by Section 2. If they differ, every such square coefficient vanishes in B. Yet in A its transfer between those groups is the tensor product of the two mixed corners, each a nonzero family. Choose one nonzero entry of each and the corresponding pure preparation and test. This contradicts equality. Thus $`\alpha_f=\beta_f=\sigma_f`$.

Pull B back to A by the now coherent block maps. From this point the boundaries and the single-edge and matched pair preparations and tests are identical. For each fixed $`r`$, square equality says

```math
K^{A,i}_{1,r}\otimes K^{A,j}_{2,r}
 =K^{B,i}_{1,r}\otimes K^{B,j}_{2,r}
```

for all physical choices at the mixed corners. There are no unobserved labels in this formula beyond the contractions defining the two transfers. Include each physical index in the corresponding factor space. Equality of two nonzero pure tensors leaves a scalar and its inverse. Feeding the boundary vector as in the preceding paragraph gives identical nonzero families of single-edge preparations, fixing this scalar to one. Consequently **each mixed corner transfer separately** agrees, label by label.

## 4. Reading the full tensor

The remaining seven-site patch, with arrows rightward and upward, is

```math
\begin{matrix}
 K_1 & D_N & \cdot\\
 P_W & T & D_E\\
 \cdot & P_S & K_2
 \end{matrix}
```

where $`P_W,P_S`$ are joint preparations, $`D_N,D_E`$ joint tests, and $`K_1,K_2`$ the already determined mixed transfers. The omitted corners contain no vertices. For fixed central face labels $`(l,u,w,r)`$ and any desired input vectors and output covectors of individual central blocks, proceed as follows.

At the west producer select a pure tensor feeding the desired west vector and a vector into the NW bypass $`K_1`$ with label $`u`$. At the north tester select the desired north covector and a covector on the bypass output with label $`u`$. Select the two bypass legs and its physical index so its pairing is nonzero, possible by Section 3. Independently do the same on the south and east sides with $`K_2`$ and label $`w`$. These selections are possible by the joint spans. The common label $`l`$ of the two producers and $`r`$ of the two testers match precisely as required by the central tensor. If a leg block is zero there is no entry to determine.

With these linear combinations the coefficient is the chosen matrix element of $`T^i`$ times the two nonzero bypass scalars. Indeed the two bypasses share no further faces with one another, and the producer and tester selections already fix every central label. All four selecting families and both scalars are identical in the aligned systems. Division proves equality of every block entry, including entries that do not occur with both inputs fixed to the boundary. This proves the asserted intertwining.

Conversely the intertwiners cancel on internal edges, the face bijections reindex all sums, and the boundary requirements handle the perimeter. Uniqueness follows from the spanning domino maps and nonempty face groups. In categorical language a face bijection gives the equivalence on its simple objects, extended additively. The block isomorphisms are the natural bond identifications between the corresponding semisimple functors. The tensor equation is compatibility with each site generator. By freeness it extends under composition and tensoring. Changing the chosen representatives of the simples gives the usual equivalence up to isomorphism. This proves the local module-category formulation.

## Reproduction

The test uses two labels per face, one-dimensional blocks and eight physical indices. The index combines the two preserved labels and the XOR of the other two. Hence local cyclic and cocyclic rank eight is possible although the full space of allowed tensor entries has dimension sixteen. Exact rational arithmetic recovers the bond maps over a nonuniform grid. The final test independently sums over face labels on the seven-site shape before and after an intentional central perturbation.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
