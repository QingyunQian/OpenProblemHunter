# A two-dimensional locality obstruction for transversal logical gates

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This partial answer to [PC-90433](https://github.com/OpenRSI-Foundation/physics-commons/issues/3548) applies to qubit stabilizer codes with checks on a two-dimensional complex whose bounded balls are acyclic away from a small exceptional region. The [examples](cayley.md) include the explicit good codes on left-right Ramanujan Cayley complexes from the lifted-product and quantum Tanner constructions. The argument is local in this geometry, even when the graphs are expanders.

## Results and proof guide

For the two specified arithmetic families, the forbidden operation in PC-90433 is already **one** logical T address. The argument covers any subspace of either code and any choice of its encoding. It also gives a logarithmic propagation lower bound for several classes of non-Clifford logical operations. It does not cover all sparse codes.

| Statement | Where to read the proof |
|---|---|
| A local function of three arguments that vanishes on all three stabilizer inputs also vanishes on suitably cleaned inputs | [Transfer lemma](transfer.md) |
| Diagonal gates on any invariant subspace, and products of individual unitaries taking a whole code to a stabilizer code | The theorem below |
| Two short proofs with smaller sufficient radii, including physical third-level gates | [Propagation](propagation.md) |
| Arbitrary permutations of computational strings with phases, between stabilizer codes | [Simultaneous lifting](monomial.md) |
| A common stabilizer basis for the conjugated Paulis, including every generalized semi-Clifford gate of bounded propagation | [Common basis](frame.md) and [fourth- and fifth-level examples](higher.md) |
| Arbitrary disjoint correctable blocks admit a physical generalized semi-Clifford replacement with propagation at most $6r+9b$ for check radius $r$ and block diameter $b$ | [Physical reduction](blocks.md) and [short logical corollary](logical.md) |
| Verification of the two good families and the $\Omega(\log n)$ propagation bounds | [Cayley construction](cayley.md) and [quantitative version](scales.md) |
| Finite checks and sources | [Reproduction notes](log.md), [block tests](block-log.md) and [dated record](trace/README.md) |

There is also a constraint **without any geometric assumption** on a hypothetical positive answer to PC-90433. Between any two fully addressable codes, a tensor product of arbitrary unitary maps on disjoint correctable blocks must permute the rays of their specified logical computational bases. The conclusion is independent of the chosen partition and persists through any sequence of such maps among fully addressable codes. See the [uniqueness proof](logical.md).

The core proof uses only local agreement of allowed binary patterns with those produced by local checks, plus exactness of the cellular chains of small balls. When three independent arguments are available, three successive coefficient comparisons reduce the remaining obstruction to a local two-cycle. The two-dimensional complex has no such nonzero cycles in the prescribed balls. This works on certain expander geometries with fast growth of balls. The extension to nonlocal stabilizer bases keeps track of Pauli phases when local displacements are lifted, and the block reduction uses a finite 2-group to select bases consistently over all classical control sectors.

## Theorem

Use the metric cell complex $X$, exceptional vertices $B$ and radii $R_j,L_j$ of [the transfer lemma](transfer.md). In particular the complex has dimension at most two. For each nonexceptional vertex the balls at radii $R_0,3R_0,9R_0,27R_0,81R_0$ must have zero reduced integral homology in degrees zero, one **and two**. Assign the physical qubits to vertices. Take a qubit stabilizer code $\mathcal Q$ of distance $d\ge2$ whose stabilizer has generators each supported inside a ball of radius $r<R_0$. Assume each of the following regions separately contains fewer than $d$ qubits.

* Each ball of radius $243R_0$.
* The union of the balls of radius $485R_0$ about exceptional vertices.

Then the following hold.

1. On **any subspace** of $\mathcal Q$ preserved by a product of diagonal phase gates, each supported in a ball of radius $R_0-r$, the ratio of any two eigenvalues is a fourth root of unity. This excludes even one individual T address on any such subspace in any encoding. The factors can have arbitrary angles and can depend on all the bits in their ball.
2. If such a product carries $\mathcal Q$ onto any stabilizer code, it agrees on $\mathcal Q$, up to global phase, with a physical Clifford unitary. The Clifford can be taken diagonal.
3. If **any product of single-qubit unitaries** carries $\mathcal Q$ onto a stabilizer code, it agrees on $\mathcal Q$, up to global phase, with a physical Clifford unitary. In particular a transversal automorphism acts by a logical Clifford in stabilizer coordinates. In any encoding onto the full code it cannot realize T on one bit and identity elsewhere.

The Clifford witnesses in parts 2 and 3 may be nonlocal. In particular, the statement permits a product of single-qubit unitaries to connect two different local-Clifford classes of stabilizer states. It asserts equality of the actions of two unitaries on a specified input subspace. For part 1 the target subspace must be the same as the input subspace. Part 3 concerns the full code as input.

For bounded-degree geometries with uniformly bounded qubit multiplicity per vertex, fixed radii and linear distance, it suffices that the number of exceptional vertices is $o(n)$. No rate assumption enters. The arguments require no CSS presentation. In parts 1 and 2 it suffices to bound the supports of the generators' X/Y positions. Part 3 uses their full supports.

## 1. Computational support and cleaning

Write $A$ for the binary span of the flip strings of stabilizers, with X or Y at a flipped qubit. Write $S$ for the pure-Z stabilizer support space, and $C=S^\perp$. Then $A\subseteq C$. The computational strings with nonzero projection onto $\mathcal Q$ are precisely the points of an affine space $x_0+C$. Indeed, in the stabilizer projector expansion only the pure-Z subgroup contributes to its diagonal, giving the indicator of their signed constraints up to normalization. For any input string $x$ in this affine space the projection of $|x\rangle$ has support exactly $x+A$. To see this, all stabilizers send it into that coset, and stabilizers realizing each flip relate the amplitudes throughout the coset by nonzero phases. In particular, amplitudes of a code vector on any occupied coset are fixed relative to each other.

If $J$ contains fewer than $d$ sites, then $A|_J=C|_J$. In fact each binary linear functional on $J$ annihilating $A|_J$ gives a Z operator supported on $J$ commuting with the stabilizer. By the distance it lies in the stabilizer up to phase. Its support belongs to $S$, proving equality by duality. Thus (1) of [the transfer lemma](transfer.md) holds. Also each $x\in C$ has some $a\in A$ such that $x+a$ vanishes on the whole exceptional region $D$ there.

## 2. Diagonal layers

Write the diagonal phase at the supported string $x_0+x$ as $\exp(2\pi\mathrm i F(x))$ for $F:C\to\mathbf R/\mathbf Z$. Choose $F$ by summing the individual local phases as elements of this additive group. For $\Delta_u F(x)=F(x+u)-F(x)$ put
$$
              f(u,v,w)=\Delta_u\Delta_v\Delta_w F(0).
$$
Each summand of $f$ reads a single allowed ball and vanishes if one of the three restricted inputs is zero.

First suppose a nonzero subspace of $\mathcal Q$ is preserved. Choose $x_0$ in any coset with nonzero amplitude in that subspace. On each occupied coset the phases are constant, since applying the gate preserves the required stabilizer amplitude ratios. Thus $F$ is constant on $A$ and $f$ vanishes on $A^3$. Use [the transfer lemma](transfer.md) to conclude
$$
             0=f(x,x,x)=4(F(x)-F(0))
                   \qquad(x\in C,\ x|_D=0)
$$
because $\Delta_x^2=-2\Delta_x$. By cleaning, every occupied coset has such a representative relative to $x_0$. All eigenvalues on the subspace occur as physical phases on occupied strings, as is seen by taking an eigenvector. This proves part 1.

Now suppose a diagonal product carries $\mathcal Q$ onto a stabilizer code $\mathcal Q'$. With $P,P'$ the two projectors, diagonality and $P'=UPU^\dagger$ preserve their entrywise zero patterns. Hence the affine support and flip space are identical by Section 1. For each $a\in A$ compare an input and an output stabilizer with flip $a$. Such a Pauli acts on a computational string by translation by $a$ times a constant fourth root of unity and a binary character. Comparing the two amplitude ratios on the code vectors gives
$$
                       \Delta_a F(x)=c_a+\tfrac12 z_a\cdot x
                                       \quad\text{in }\mathbf R/\mathbf Z
                             \qquad(x\in C)
$$
for a constant $c_a$ and a binary linear functional $z_a$. Consequently any threefold difference with one direction in $A$ is zero everywhere. The [transfer lemma](transfer.md) again proves $f=0$ when its arguments vanish on $D$. We may clean each argument separately. Indeed $\Delta_{u+a}=\Delta_u+\Delta_a+\Delta_u\Delta_a$, and the extra terms vanish after the other two differences. Thus $f=0$ on all $C^3$.

Vanishing of the third differences at zero implies vanishing at every point. Inserting a sum in one slot proves the vanishing of fourth differences at zero by the same difference identity, which suffices to change the base point. In a binary basis $(v_i)$ of $C$ the function therefore has the form
$$
 F\!\left(\sum_i y_i v_i\right)
       =F(0)+\sum_i \tfrac{a_i}4 y_i+
                           \sum_{i<j}\tfrac{a_{ij}}2 y_i y_j
                                      \quad\text{in }\mathbf R/\mathbf Z
$$
for integers $a_i,a_{ij}$. Indeed successive differences give the square-free expansion and repeating directions shows $4\Delta_{v_i}F=0$ and $2\Delta_{v_i}\Delta_{v_j}F=0$. Extend the basis to the full physical binary space, first translating by $x_0$ for the affine support. The binary affine coordinate change is implemented by X, SWAP and CNOT gates via elimination. The displayed phase is implemented in those coordinates by powers of S and controlled Z. Undoing the coordinate change gives a diagonal Clifford agreeing throughout the physical support up to global phase. This proves part 2.

## 3. Reduction of single-qubit factors

We give the local-axis argument for general stabilizer projectors. Related minimal-support and diagonal-phase arguments appear for graph states and CSS inputs in [Wang, Lemma D.1](https://arxiv.org/pdf/2612.11944#page=24) and [Theorem II.4](https://arxiv.org/pdf/2612.11944#page=3).

Let $U=\bigotimes_j U_j$ carry the input stabilizer code onto a stabilizer code. Every qubit $j$ is in some stabilizer support since otherwise a one-qubit nonidentity Pauli on it would give a distance-one logical operator. Among stabilizer supports containing $j$ choose one minimal by inclusion, $T$. Use the subgroup of stabilizers supported in $T$, and its local binary Pauli labels at $j$.

For the normalized projector, the reduced operator on any subset is the sum of the Pauli terms supported there, times the inverse dimension of that subset's Hilbert space. Conjugation by a product of one-qubit unitaries preserves the subspace of operator terms of each exact support, since it preserves identity and traceless operators on each qubit. Thus $T$ is also minimal among supports containing $j$ in the output. In the reduced operator on $T$, take the component traceless at $j$. Its coefficient space on $j$ is the span of the nonidentity Pauli axes that occur there. In fact no two distinct stabilizers supported in $T$ can have identical restrictions up to sign off $j$ unless their product has support $\{j\}$. For $|T|>1$ this is excluded by minimality. For $|T|=1$ the subgroup is already generated by a single Pauli by commutativity. The coefficient space consequently has dimension one or three, and is sent by $U_j$ to that of the output. When it has dimension one this gives a Pauli axis sent to a signed Pauli axis.

If the dimension is three, choose two stabilizers in $T$ with different nonidentity axes at $j$. Both and their product have full support $T$, by minimality. Their three axes are therefore distinct at every qubit of $T$. Any stabilizer in the subgroup acting trivially at $j$ must be the identity. Otherwise multiplying it by one of the three matching its axis at another site would shrink the support while retaining $j$. Thus the nonidentity stabilizers supported in $T$ are exactly these three, in both codes.

For $|T|\ge3$ consider any pair of sites in $T$. In the three-term sum of the reduced operator with the identity removed, the three factors on the remaining sites are linearly independent by Pauli orthogonality. The coefficient space on the pair is thus the span of three matched Pauli products. Ordering the axes at the two sites makes it the subspace of diagonal $3\times3$ coefficient matrices, in the source and separately in the target. Each of the three matched products is carried to a rank-one matrix in the target diagonal subspace. Every such matrix has just one nonzero diagonal entry. Consequently the two single-qubit factors permute the Pauli axes up to signs and are Clifford.

For $|T|=2$ the two independent checks instead fix a Bell state on the pair in each code. These are tensor factors of their codes because the joint positive eigenspace on the pair has dimension one. The fixed states are related by a product of two single-qubit Cliffords. Indeed one may send the two matched axes on each site to X and Z and correct both check signs by Paulis. Replace the two unitaries by this Clifford product, absorbing a global phase. Such isolated Bell pairs are disjoint, since a pure entangled marginal on one pair excludes a second pure entangled marginal overlapping it in one qubit. These replacements leave the action unchanged on the input code up to global phase.

We have now arranged that each local unitary sends some Pauli axis to a signed Pauli axis. By independent input and output single-qubit Clifford changes of basis we can therefore make every factor commute with Z. The transformed input code still has distance $d$ and the given supports of its generators. Part 2 applies to this diagonal product, and undoing the basis changes proves part 3.

In the automorphism case a physical Clifford preserving the code normalizes its stabilizer and acts on the logical Paulis by a signed permutation. Its conjugation action on the operator space thus has integer trace, equal to the squared modulus of its ordinary logical trace. For T on a single logical qubit and identity on the others this squared modulus is $4^{k-1}(2+\sqrt2)$ for $k\ge1$. This excludes such an action under an arbitrary change of logical basis.

## Scope

The theorem on this page deals with diagonal products in the given geometry and separately with tensor products of one-qubit gates. The extensions listed above include arbitrary gates on disjoint bounded-diameter blocks with the stronger radius hypotheses in those files. No general assertion is made for overlapping layers of arbitrary entangling gates with intermediate states outside stabilizer codes. It also leaves open the existence of good LDPC codes on other geometries with the transversal T addressability of PC-90433.

OpenAI Codex assisted with proof development and verification.
