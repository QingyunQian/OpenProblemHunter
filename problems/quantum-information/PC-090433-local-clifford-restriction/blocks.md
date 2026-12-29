# Arbitrary unitaries on disjoint blocks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We prove the Clifford restriction for a tensor product of arbitrary entangling gates on disjoint blocks of bounded diameter. The main step is a reduction to a generalized semi-Clifford unitary of controlled propagation on the same physical qubits. We allow entangled stabilizer bases across far-apart blocks.

## Statement

Let $\mathcal Q$ be a qubit stabilizer code with generators supported on radius-$r$ balls. Partition the qubits into blocks of diameter at most $b$. Assume each block is correctable, in the sense that compression of every operator on it to $\mathcal Q$ is scalar. Suppose $U=\bigotimes_i U_i$ carries $\mathcal Q$ onto a stabilizer code $\mathcal Q'$.

**Reduction.** There exists a unitary $\widehat U$ agreeing with $U$ on $\mathcal Q$, of propagation at most
$$
                             s_*=6r+9b,
$$
which permutes the rays of one complete stabilizer basis onto the rays of another. Equivalently $\widehat U=C_{\rm out} M C_{\rm in}$ for Clifford operators and a computational-basis monomial $M$. Only the overall propagation is bounded in this assertion.

**Consequence.** Under the geometric and size hypotheses of [the common-basis theorem](frame.md) with $s=s_*$, $U$ induces a Clifford isomorphism of the two codes. These hypotheses imply single-block correctability by distance. In particular the consequence applies eventually for fixed $r,b$ on the linear-distance families in [the examples](cayley.md).

For a comparison with earlier work on identical code copies see [the research notes](block-log.md). A related [purely logical restriction](logical.md) admits a shorter proof. It gives no physical propagation estimate.

We prove the reduction below. It uses no homological hypothesis. All basis changes used inside individual blocks to identify Pauli factors can be made by Clifford operators, by extending symplectic pairs and independent commuting labels to binary symplectic bases.

## 1. First reductions and the use of controls

For a stabilizer code, the reduced normalized projector on any set is proportional to the projector for the subgroup supported on that set, by the Pauli expansion. Inside each block, put all one-block stabilizers into standard form by a Clifford, in the input and output separately. They fix some qubits to zero. The numbers of fixed qubits agree by the spectrum of the reduced projector, and $U_i$ restricts to a unitary between the remaining factors with these qubits fixed. Keep the fixed qubits unchanged in these coordinates and omit them from the argument. Denote the resulting codes by $Q,Q'$.

Each individual block of $Q$ or $Q'$ now has maximally mixed marginal. There is no nontrivial one-block stabilizer, and correctability still holds on each block, also in the output by pulling operators back. In particular the binary stabilizer of $Q$ restricts onto the **entire Pauli label space** on each block. Its annihilator there would give a Pauli centralizing the stabilizer and supported on that block, necessarily scalar on the code by correctability and hence a stabilizer up to phase. The same holds for $Q'$.

Call two distinct blocks neighbors for this proof if some stabilizer of $Q$ is supported on their union and acts nontrivially on both. Their union has diameter at most $2r+2b$. Indeed a stabilizer generator must anticommute with that stabilizer's restriction on the first block by the full restriction property. It must then touch the other block as well. We may use the original generators conjugated by the one-block Cliffords and restricted past the fixed qubits, since their restrictions generate the remaining stabilizer. Any original generator touching both blocks has two sites at distance at most $2r$, one in each block. This proves the bound. Further changes of Pauli coordinates within blocks preserve the neighbor relation.

We will progressively identify some qubits in each block as **controls** in their computational basis. Write $t=(t_i)_i$ for a full assignment, and call it allowed when projection of $Q$ onto that assignment is nonzero. A conditional code is the image subspace of that projection on the remaining qubits. For every allowed $t$ it is a stabilizer code whose unsigned stabilizer labels are independent of $t$. Indeed taking the diagonal block of the code projector retains exactly the stabilizers with zero flip on the controls. Restricting them to the remaining qubits introduces signs from $t$. The signed group is consistent because the projection is nonzero. The range of this diagonal block is the conditional code. Equivalently it is spanned by the partial inner products of input code vectors with the specified control basis vector.

We maintain the following description in fixed block Clifford coordinates.

* On each side, besides the controls there may be previously separated Bell factors between pairs of blocks. For each allowed $t$ the conditional code is the product of specified Bell-basis rays on those factors and a residual stabilizer code $R_t$. The Bell labels can depend on $t$. The unsigned residual stabilizer is independent of $t$.
* The block unitary sends its control labels by a permutation $\pi_i$. On each input control label $t_i$ it acts by a tensor product of unitaries on its previously separated Bell halves and a unitary $V_i(t_i)$ on the residual factor. Scalar phases can be included in these unitaries, allowing also a one-dimensional residual factor. The product $\pi$ bijects the allowed assignments. For each such $t$, the tensor product of the $V_i(t_i)$ maps $R_t$ onto $R'_{\pi(t)}$, and each pair of corresponding Bell factors is mapped between the specified rays.

This holds initially with no controls or Bell factors. Every individual $t_i$ occurs since the original one-block marginal is maximally mixed. All ensuing control and Bell coordinates are chosen by fixed Clifford changes within the residual factors, never by a change of Pauli axes depending on the current control label.

## 2. Extracting single-block and pair factors

The following steps are repeated on the residual codes. The relevant unsigned Pauli spaces do not depend on the control assignment. Comparisons here concern the normalized projectors of the two conditional codes. The conditional unitary maps the two subspaces onto each other, so it transports these projectors even without a calculation of any sector probabilities. In using a block unitary $V_i(t_i)$ we can always extend the local label to an allowed global assignment.

**Single-block stabilizers.** If the residual stabilizer has a nontrivial subgroup supported in one block, put all such subgroups into standard Z form simultaneously in their respective blocks. Do this also on the output side. Their ranks agree by the one-block spectra for the conditional codes. The signs fix new local bit labels for each allowed global assignment. At fixed $t_i$ every possible new bit label occurs as the other control labels vary. In fact the original one-block marginal is maximally mixed, so measuring these bits jointly with $t_i$ gives positive probability to every outcome. Each conditional code has definite values for these bits. For any such outcome the local residual support is exactly the fixed bit vector times the unconstrained remaining block, by the reduced projector formula. Thus $V_i(t_i)$ carries each entire local sector onto another such sector. The sector assignment is well defined because distinct output labels have orthogonal supports. It is a permutation. Add these qubits to the controls and repeat.

**Pair stabilizers.** Suppose now there are no one-block residual stabilizers. For two different residual blocks $i,j$ take the binary stabilizers supported on the pair. Their restrictions inject into each end. Denote their images by $L_{ij}$ on $i$ and $L_{ji}$ on $j$. The pair subgroup is the graph of a symplectic-pairing-preserving isomorphism $L_{ij}\to L_{ji}$, since the two local commutation signs must cancel. For $k\ne i,j$ we have $L_{ij}\perp L_{ik}$ by commutativity.

Let $Z_{ij}$ be the radical of the pairing on $L_{ij}$. Choose a nondegenerate complement $B_{ij}$ there and its matched complement $B_{ji}$ on the other end. The various nondegenerate factors in one block are mutually orthogonal and form a direct sum. The span $Z_i=\sum_{j\ne i} Z_{ij}$ is isotropic and orthogonal to all these factors. Put each $B_{ij}$ on its own set of qubits, with the matched labels on $j$ chosen in the same order. The full matched X and Z constraints give Bell pairs on these qubits, with signs that may depend on $t$. Put $Z_i$ on Z axes on separate qubits. Dependencies among the different $Z_{ij}$ are allowed. Make the corresponding choices independently for the output.

Here is why the unitaries respect this factorization. The operator coefficient space on $i$ of the two-block reduced projector is the complex span of the Paulis in $L_{ij}$. Indeed the terms on $j$ are linearly independent by injectivity. This space is an algebra and its center is the span for $Z_{ij}$, by conjugating with its Paulis. Both spaces map to their output counterparts by conjugation by $V_i(t_i)$, since the two-block marginals are related by the two local unitaries. This gives equal dimensions for the matched matrix factors and carries the algebra generated by all the centers onto its output counterpart. The latter statement identifies a permutation of the new joint classical labels for $Z_i$, since the minimal central projections of this commutative algebra are their joint sectors. Add those bits to the controls.

Inside each sector the algebra for $L_{ij}$ acts as the full matrix algebra on the $B_{ij}$ factor, tensored with identity on the other factors. Thus the restricted unitary splits as a tensor product on the separate Bell halves and the remaining residual factor. To see this, implement its isomorphism of each full matrix factor by a unitary on that factor using matrix units. Removing those unitaries leaves an operator in the joint commutant, acting only on the remaining factor. The matched Bell signs fix a pure state on each pair for each allowed assignment, so these factors separate from the conditional code. This proves the maintained description after the pair step, including the exact phases if the local factorizations are taken as equalities of operators.

If the initial codes $Q,Q'$ have any two-block stabilizers, the pair step is the first step, since their one-block subgroups are trivial. It removes **all original two-block stabilizers from the residual factors**. For each original pair their supported stabilizers act only on the first extracted Bell factors and controls, by construction. All subsequent block changes act only on residual factors. If no such original pair exists the same support assertion holds vacuously.

## 3. Completing the Bell actions

We specify replacements for the extracted Bell gates. These can be performed after all the factors are identified. The replacements preserve the action on $Q$, including the relative phases of its control sectors.

In the first pair step, each extracted Bell factor belongs to a neighbor pair and is fixed to one Bell ray in the input and one in the output, independently of the new controls, since there were no old controls. For any allowed values of the two endpoint controls the original two half-gates send the input ray to the output ray with a definite phase. Replace their tensor product on this sector by a permutation of the whole Bell basis with phases that agrees **exactly on this vector**. For incompatible endpoint labels use any permutation of the Bell basis with phases. This is a unitary controlled by the two endpoint labels inside the neighbor pair.

For **every later pair step**, fix two endpoint control values allowed together at that step, including any controls just extracted there. As the other controls vary over compatible assignments, every Bell label of the newly separated pair factor occurs. Indeed the reduced normalized projector of the original $Q$ on the two blocks, in the current coordinates, is the identity up to normalization on all factors untouched by the initial pair step, tensored with a state on the first extracted factors. This follows from the last paragraph of Section 2 and the stabilizer expansion. Conditioning on the local controls of the two blocks leaves the new Bell factor maximally mixed. Measuring all the controls and averaging over the other outcomes gives this same marginal, while at each full outcome the new Bell factor is in a definite Bell ray. Hence all Bell labels occur.

The two half-gates for fixed endpoint labels must therefore map the entire Bell basis to the corresponding output Bell basis up to phases. If the endpoints are not neighbors, the original two-block marginal is maximally mixed, so all endpoint control values are compatible and the original tensor product of half-gates already has the needed property everywhere. Keep those gates separate at the two ends. If they are neighbors, extend their action on incompatible control pairs by an arbitrary Bell-basis permutation with phases. This affects only sectors absent from the input code. Thus even a Bell basis across distant blocks introduces no long-range gate.

## 4. Local logical operators in the residual code

Once there are no single-block or two-block residual stabilizers, one must still account for possible logical operators on one residual block. The conditional codes need not inherit the original distance.

Let $N_i$ be the labels of Paulis supported on residual block $i$ that centralize the residual stabilizer. The full algebra of block operators preserving $R_t$ and its orthogonal complement is exactly the span of these Paulis. To prove this, expand the operator in Paulis and group terms by their commutation signs with the stabilizers. Distinct signs take $R_t$ to orthogonal syndrome spaces. All nonzero-syndrome components must therefore annihilate $R_t$. Each such component is zero since the block marginal has full rank. The converse follows directly. The same proof works on the output. Thus $V_i(t_i)$ transports this algebra and its center to their output versions.

If the center is nontrivial in some block, write the radical of $N_i$ on new Z coordinates and add the corresponding labels to the controls. The center identifies the sectors on each side and $V_i(t_i)$ permutes them, by the same central-projection argument as before. Conditioning on the new controls again gives stabilizer codes with fixed unsigned labels. Return to Section 2, checking single-block and then pair subgroups before looking again at local logical centers.

Every extraction removes at least one residual qubit. At termination the residual stabilizer has no nontrivial support on one or two blocks and each $N_i$ is nondegenerate, allowing the zero space. Put each $N_i$ on a set of free qubits by block Cliffords. The residual stabilizer acts trivially on these, so their full Hilbert space factors off the residual code. The algebra argument gives a tensor product of a unitary $F_i(t_i)$ on the free qubits and a unitary $D_i(t_i)$ on the rest. After removing the free factors, write $T_t$ for the remaining code. It has no one- or two-block stabilizers and no nonidentity one-block centralizer Pauli. These statements hold also on the output.

### The free factors have fixed Clifford frames

Return to the original code $Q$ in the final block coordinates. Let $A$ denote the group of flips of its stabilizers on the controls. The minimal nonempty control supports of code vectors are exactly the allowed orbits $t+A$. In fact all supports are unions of orbits by the stabilizer action. For each allowed $t$, projecting some vector with definite controls $t$ onto $Q$ gives a nonzero vector supported on just this orbit, by the stabilizer expansion. The control permutation $\pi$ therefore bijects these orbits with the output orbits. Here we use the original block product before the optional replacements of Section 3.

Take any input stabilizer $g$ with control flip $a$. For an allowed $t$, choose an output stabilizer $g'$ whose control flip carries $\pi(t)$ to $\pi(t+a)$. Within every code vector the conditional components at $t$ and $t+a$ are related by the restriction of $g$ to the noncontrol factors up to the fixed phase on the control basis vector. Applying $U$ gives the analogous relation using $g'$. Therefore on the full conditional subspace at $t$, applying the noncontrol part of $g$ and then the conditional unitary at $t+a$ agrees up to a scalar with applying the conditional unitary at $t$ and then the noncontrol part of $g'$. On a free factor $i$ this implies
$$
              F_i(t_i+a_i) P_{g,i}
                      \ \propto\ P_{g',i} F_i(t_i),               \tag{1}
$$
where the two $P$'s are Pauli restrictions to that free factor. Indeed the factor is the full Hilbert space and both sides of the comparison split as tensor products across it. Equality on all free input vectors times any fixed nonzero vector on the other factors gives proportionality.

By full restriction of the original stabilizer on block $i$, we may prescribe $a_i=0$ and prescribe $P_{g,i}$ arbitrarily. Hence each $F_i(t_i)$ is Clifford. We may also prescribe any $a_i$ and identity on the free factor. Taking an allowed assignment with $t_i=0$ in (1) shows that all $F_i(t_i)$ differ from $F_i(0)$ by left Paulis up to phases. Thus one input stabilizer basis and one output stabilizer basis work on this factor for every control value.

## 5. The final residual factors

Use the fixed block coordinates to identify the input and output Pauli label spaces on the final residual factors. Their dimensions agree by the matched dimensions in the preceding reductions. The spaces $T_t$ have the same unsigned stabilizer for all allowed $t$. Choose one allowed assignment $t^0$. Every $T_t$ is carried onto $T_{t^0}$ by some Pauli since differences of consistent stabilizer signs are characters and each character is realized by symplectic pairing. The same holds for the output. Consequently, after multiplying $\bigotimes_i D_i(t_i)$ on either side by suitable tensor-product Paulis, we obtain a family $J(t)$ of block products all mapping $T_{t^0}$ onto $T'_{\pi(t^0)}$.

Let $G$ be the group of all block-product automorphisms of the fixed output code $T'_{\pi(t^0)}$, viewed in the product of the projective unitary groups of its blocks. This is well defined since tensor factors are unique up to phase. Write $G_i$ for its projection at $i$. For each $j\ne i$ the subgroup of $G_i$ whose elements have a lift in $G$ acting trivially at $j$ is normal in $G_i$. Denote their intersection by $L_i$.

Let $\mathcal P_i$ be the projective Pauli group of this residual block. Then
$$
              \mathcal P_i,\quad D_i(u)\mathcal P_i D_i(u)^\dagger
                             \ \le\ L_i                           \tag{2}
$$
for every local control value $u$. Indeed the Pauli centralizer of either fixed code restricts onto the full Pauli label space on each pair by absence of two-block stabilizers and symplectic duality. Thus one may lift any Pauli on $i$ with identity on any specified other $j$. For the conjugated group use $J(t)$ with $t_i=u$ and lift on the input code. Any outer Pauli change can be removed at $i$ by conjugating with a member of $\mathcal P_i$. The same argument uses one-block surjectivity if there is only one block. Also
$$
                           D_i(u)D_i(0)^\dagger\ \in G_i .        \tag{3}
$$
Take $J(t)J(v)^\dagger$ with $t_i=u,v_i=0$ and remove the Pauli factors by (2), moving any middle Pauli past $D_i(u)$ by conjugation.

The group $L_i$ is nilpotent. In a left-nested commutator of arbitrary elements of $L_i$, lift one argument for each $j\ne i$ to be projectively trivial on $j$. Use length at least two and at least the number of other blocks. The resulting commutator preserves the fixed code and acts only on $i$ up to phase. It is scalar by the local algebra argument of Section 4 and the absence of nonidentity one-block centralizer Paulis. This gives a fixed commutator length at which all simple commutators vanish, proving nilpotence.

Let $B_i$ be the normal subgroup of $G_i$ generated by all groups in (2). It lies in $L_i$ and is nilpotent. It is also finite. The projective centralizer of $\mathcal P_i$ is $\mathcal P_i$, since its elements are simultaneous eigenoperators for Pauli conjugations and the Pauli basis has distinct characters. Thus the center of $B_i$ is finite. If a term $Z_k$ of its upper central series is finite, conjugation of any given Pauli by an element of $Z_{k+1}$ gives that Pauli times an element of $Z_k$. This gives finitely many images of the Pauli list and the fibers have size at most $|\mathcal P_i|$ by the same centralizer argument. Nilpotence now gives finiteness. The finite nilpotent group $B_i$ is generated by involutions and hence is a 2-group, by its direct product decomposition into Sylow subgroups. Finally $G_i$ is finite, since it normalizes the finite group $B_i$ containing all Paulis, so the same finite-image and finite-fiber argument applies.

The need for another step is that the various $D_i(u)$ can have different input frames. We will change the conditional gates by actual code fixers before selecting a common frame.

## 6. Simultaneous choice by a finite group of functions

Write $M_i=G_i/B_i$. On the set $\Omega$ of **all** control strings, including incompatible ones, define the function $d$ into $\prod_i M_i$ by
$$
               d_i(t)=D_i(t_i)D_i(0)^\dagger \pmod{B_i} .
$$
This is defined by (3). The group $A$ of input stabilizer flips on the controls acts on functions by $(a\cdot f)(t)=f(t+a)$. Put
$$
          c_a(t)=d(t)d(t+a)^{-1},\qquad
          c_{a+b}=c_a\,(a\cdot c_b).
$$
Let $H$ be the finite group of functions generated by all $A$-translates of $c_a$ for $a\in A$. It suffices to use the flips of an input generating list and their translates, by the displayed identity. Every function in $H$ has its component at $i$ depending only on $t_i$.

In $H\rtimes A$ the graph $\{(c_a,a):a\in A\}$ is a 2-subgroup by the identity above. Choose a Sylow 2-subgroup $P$ containing $\{(1,a):a\in A\}$. Some conjugate of the graph lies in $P$, and we may take the conjugating element to be $(g,0)$ with $g\in H$. Indeed remove its left translation factor, which belongs to $P$. Thus, writing $m=g d$,
$$
                    m(t)m(t+a)^{-1}\ \in (P\cap H)(t)
                               \qquad(a\in A).
$$
Here the right hand side denotes the image under evaluation at $t$. The subgroup $P\cap H$ is stable under $A$. Its evaluation on component $i$ at the all-zero string is a fixed 2-subgroup $Y_i$ of $M_i$. Since $A$ restricts onto all control flips on any one block by Section 1, evaluating with $t=0$ and varying $a$ gives
$$
                        m_i(u)m_i(0)^{-1}\in Y_i                 \tag{4}
$$
for every $u$, taking inverses where necessary. The inverse image $\widetilde Y_i$ of $Y_i$ in $G_i$ is a 2-group since its kernel is $B_i$.

## 7. Implementing the function by local code fixers

We realize $g$ by an output unitary fixing $Q'$ **pointwise**, including the phases on all allowed sectors. This will turn the abstract change in (4) into a replacement of the physical gate. Throughout this section use the block coordinates already chosen, and denote by $U_0$ the original product after the Bell completions of Section 3. It agrees on $Q$ with the original product, so $U_0^\dagger$ also agrees with $U^\dagger$ on $Q'$. It still has the same control permutation $\pi$ and the same residual factors $D_i(t_i)$, including on incompatible assignments.

Take one original input stabilizer generator $p$ in the chosen coordinates with flip $a$ on the controls. Its block support $J$ is contained in the union of the blocks meeting one original radius-$r$ ball. This union has diameter at most $D=2r+2b$. First use the original block product $U$ in these coordinates, before the Bell completions. The unitary $U p U^\dagger$ fixes $Q'$ pointwise, is supported in $J$, and sends the output controls by
$$
                        \lambda_a:\pi(t)\longmapsto\pi(t+a).
$$
This permutation acts separately on the blocks in $J$ and is the identity outside. For each compatible assignment $\tau$ of the output controls of $J$, there is an output stabilizer supported in $J$ realizing the control change $\tau\mapsto\lambda_a(\tau)$. To prove this, let $P_J$ be the projector onto the common positive eigenspace of all output stabilizers supported on $J$. The reduced-projector argument gives $(U p U^\dagger)P_J=P_J$. The diagonal block of $P_J$ at $\tau$ is nonzero. Multiplication on the left by this unitary moves it isometrically into the block with row label $\lambda_a(\tau)$ and column label $\tau$. Thus the corresponding block of $P_J$ is nonzero, and some supported stabilizer in its expansion has the stated flip.

Choose one such signed stabilizer at each compatible local label. Use it on that sector, and on all other sectors implement $\lambda_a$ with identity on the noncontrols. This defines a unitary $S_a$ supported in $J$, since the sector permutation is bijective. It fixes $Q'$ pointwise. Indeed on a code vector the component in sector $\lambda_a(\tau)$ is the chosen stabilizer applied to the component in sector $\tau$, because that stabilizer fixes the entire vector and has exactly that control flip. Incompatible labels carry no amplitude. Thus $S_a$ implements $\lambda_a$ everywhere and has only Pauli factors up to phases on the noncontrols, possibly depending on all local controls in $J$.

Now form
$$
                           K_a=S_a^\dagger U_0 p U_0^\dagger .
$$
It fixes $Q'$ pointwise and preserves every output control label. Label its sectors by the input string $t$ via $\pi(t)$. On the final residual block $i$ its conditional matrix is projectively
$$
                      P'_i D_i(t_i+a_i) P_i D_i(t_i)^\dagger ,
$$
where $P'_i,P_i$ are Paulis. Its image in $M_i$ is $d_i(t+a)d_i(t)^{-1}$ by (2), even at incompatible labels. Hence $K_a^\dagger$ realizes $c_a$. For $h\in A$, composing the $S_a$ for generator flips summing to $h$ realizes $\lambda_h$ with only conditional Paulis on the noncontrols. Conjugating a control-preserving correction by this product implements translation by $h$ on its image in the quotient groups, since the Paulis disappear there. All these operations fix $Q'$ pointwise.

It follows that some word $K$ in these operations preserves the controls and realizes $g$ on the final residual factors modulo $B_i$. Let $E_i(t)$ be its actual conditional unitary on that factor. The corresponding factor of $K U_0$ is
$$
                            \widehat D_i(t)=E_i(t)D_i(t_i).
$$
Although $E_i(t)$ may depend on additional local controls, (4) implies for every full $t\in\Omega$
$$
                    \widehat D_i(t)\widehat D_i(0)^\dagger
                                         \ \in\ \widetilde Y_i   \tag{5}
$$
projectively. Also $\widehat D_i(0)\mathcal P_i\widehat D_i(0)^\dagger\le B_i$ since $E_i(0)\in G_i$ projectively and $B_i$ is normal. Here and below $0$ may be an incompatible control assignment.

## 8. The two bases and the propagation bound

A finite projective 2-group containing the block Paulis permutes the rays of some stabilizer basis. To see this, lift it to its inverse image in the special unitary group. This is a finite 2-group because the scalar kernel has order the block dimension, a power of two. It acts irreducibly since it contains representatives of every Pauli. Every irreducible finite unitary 2-group permutes some orthonormal ray basis. Induct on the dimension. In dimension greater than one the projective image is a nontrivial finite 2-group and has nontrivial center. Lift a nonidentity central element of this image. It is nonscalar and every conjugate is a scalar multiple of it. The group permutes its distinct eigenspaces transitively by irreducibility. The stabilizer of one eigenspace acts irreducibly there, since a proper invariant subspace would give a proper invariant sum of translates. Apply induction to the image of this stabilizer on the smaller space and transport its basis across the eigenspaces. The resulting ray set is invariant.

On $m$ qubits, if the Paulis permute an orthonormal ray basis, they act transitively on it by irreducibility. The projective Pauli stabilizer of a ray has order $2^m$. Its labels commute since anticommuting Paulis cannot share an eigenvector. This is a Lagrangian, and its joint eigenbasis is the ray set because the Paulis permute its eigenspaces.

Apply this to $\widetilde Y_i$ on each final residual output block. Pull back the resulting output basis by $\widehat D_i(0)$. The input Paulis permute this input basis by the inclusion after (5), so it too is a stabilizer basis. By (5) the same two bases work for **every** control assignment.

On the other factors, $K U_0$ also maps fixed stabilizer bases to fixed stabilizer bases. On the controls it is the permutation $\pi$. On the free factors the input and output bases are those of Section 4. On the separated Bell factors they are the Bell bases of Section 3. Indeed $U_0$ maps the respective bases on these factors for all control values, and every Pauli preserves each such ray set. Therefore each $U_0 p U_0^\dagger$ preserves the output ray sets there, including on incompatible control assignments. The other operations building $K$ are conditional Paulis and blockwise permutations of the controls. Tensoring the identified bases gives the desired global bases. The unchanged fixed qubits from Section 1 can use the computational basis. Undo the input and output block Clifford coordinates to obtain $\widehat U$ agreeing with $U$ on the original code.

Finally the word for $K$ can be long. We check a uniform propagation bound independently of its length. In block coordinates all the elementary operations in that word and in $U_0$ have the following form.

* The controls are permuted separately within each block.
* Conditional on the controls, the remaining targets are disjoint factors. Use a single target for each neighboring pair's matched Bell factor, but keep the two halves as separate targets for each nonneighbor Bell factor. The latter gates always factor on the two ends, even though the basis rays can be entangled. The other targets are free or final residual factors in one block.
* Every elementary conditional gate, including any control-only phase, is supported on a union of whole blocks of diameter at most $D$. For $S_a$ this follows from its construction, for the Bell completions from the neighbor bound, and for block operations from the block diameter.

The description is closed under taking inverses. Move all control permutations to the end by relabeling conditional gates within the same blocks. Multiply all gates on each single target in their original order. This gives one gate controlled by the union of the control blocks that ever occurred with that target. Its support has diameter at most $3D$, since each contributing set has diameter at most $D$ and meets the same target of diameter at most $D$. All such combined gates on different targets commute because their common controls are read in the computational basis. The local control-only phases also commute with them and can be kept separately. A product of commuting gates of diameter at most $3D$ propagates by at most $3D$ in either direction, since gates disjoint from an initial observable cancel through the others. The final block control permutations and the two block Clifford coordinate changes add at most $3b$. Thus the propagation bound is $3D+3b=6r+9b$, completing the proof.

OpenAI Codex assisted with proof development and verification.
