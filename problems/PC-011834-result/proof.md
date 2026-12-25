# The six-point reconstruction defect is a triple-product variance under lower-order controls

A finite-size reduction of the XXZ test to diagonal observables of length at most three and an entry participation sum, plus a sufficient condition in the infinite chain.

In a real energy basis let $`B=A(t)`$. Up to a dimension-independent error bounded by the rms diagonal fluctuations for one and two insertions and the square root of the normalized fourth-power entry sum, the exact trace minus the proposed reconstruction equals three times the diagonal variance of $`ABA`$. Thus when the lower tests decay, the missing condition is both necessary and sufficient. Ergodicity in time of the infinite bulk trace state would suffice for all tests.

## Finite theorem

Use the normalized sector trace $`\tau`$ and $`\|X\|_{2,\tau}^2=\tau(X^\dagger X)`$. Write $`D`$ for sector dimension and $`E`$ for the diagonal map in an energy eigenbasis. Put $`A=Z_j`$, $`B=e^{itH}Ae^{-itH}`$, $`W=BABABA`$. For any ordered subword $`w`$ denote by $`C(w)`$ the normalized closed-index sum with all vertices distinct, exactly as in the question. Define

```math
R(W)=\sum_{\rho\in NC(6)}\prod_{S\in\rho} C(W_S),\qquad
 p=D^{-1}\sum_{ij}|A_{ij}|^4,\quad
 \delta=\max_{X=A,AB}\|E(X)-\tau(X)I\|_{2,\tau}.
```

In the formula for $`\delta`$ the two choices are $`A`$ and $`AB`$. Then

```math
\tau(W)-R(W)=3\tau(E(ABA)E(BAB))+O(\delta+\sqrt p).
```

The constant is absolute. The expression holds for arbitrary energy-basis choices. Since the Hamiltonian and $`A`$ are real in the computational basis here, one can take a real orthonormal eigenbasis even with degeneracies. In that basis the leading term is $`3\|E(ABA)\|_{2,\tau}^2`$. Indeed conjugating $`BAB`$ by the backward time evolution preserves its diagonal and gives $`A B(-t) A`$. This is the complex conjugate of $`ABA`$ and the latter has real diagonal. Both triple traces vanish by cyclicity, involution and $`\tau(A)=0`$ in this sector.

In particular, if $`\delta,p\to0`$ in a real basis, reconstruction holds **if and only if** the diagonal triple variance vanishes. This is an asymptotic equivalence at each fixed time, including zero. The theorem needs neither nondegenerate gaps nor independent entries.

## Index calculus

For a cyclic word of length $`m\le6`$, label the vertex just before its $`j`$th matrix by $`j`$. Let $`M(\pi)`$ impose equalities inside each block of a vertex partition $`\pi`$, allowing coincidences between blocks. Let $`I(\pi)`$ impose exactly this pattern. All sums have a single normalization $`1/D`$. Thus

```math
M(\pi)=\sum_{\sigma\ge\pi} I(\sigma),\qquad I(0_m)=C(w).
```


**Crossings.** Every crossing $`I(\pi)`$ is bounded in modulus by $`16\sqrt p`$. Here is the short-length argument. Choose two alternating blocks around the cycle. If a singleton vertex occurs, contract its two incident matrices by matrix multiplication, and subtract all possibilities that its index equals one of the remaining distinct indices. These are injective sums on merged patterns. The two crossing blocks persist. At most two singleton eliminations along a branch are needed, with at most four terms per elimination. Products of matrices stay contractions. Track each contracted edge by its original length.

With just two remaining distinct vertices there are at least four transitions. At least two transitions are original length one since total length is at most six. Bound loops and any extra factors by one, then apply entrywise Hölder to four transitions with measure $`D^{-1}\sum_{ij}`$. Each length-one fourth-power sum is $`p`$ since $`|B_{ij}|=|A_{ij}|`$, and every contraction has normalized fourth-power sum at most one by its row norms. This gives $`\sqrt p`$.

Three repeated vertices require all six original edges and two visits each. With no loops the graph is a doubled triangle. Its absolute sum is at most $`\mathrm{Tr}(P^3)/D\le p`$ for the symmetric doubly stochastic $`P_{ij}=|A_{ij}|^2`$, by its eigenvalues in $`[-1,1]`$. With a loop, the loop vertex cannot belong to the crossing pair. Its two visits are consecutive. Sum it out, using a contraction $`X E(Y) Z`$ across the three-edge section, and subtract the two forbidden equalities. Each of the three resulting sums has the two crossing vertices and at least three untouched transitions. This gives at most $`3\sqrt p`$. Such a core is possible only before any singleton elimination. These cases exhaust all crossings.

**Noncrossing equalities.** Let $`\gamma=(1\,2\cdots m)`$, and identify a noncrossing partition with its forward block cycles. The complementary edge cycles are $`K(\pi)=\pi^{-1}\gamma`$. They are obtained by drawing the equality polygons between the vertices, placing edge labels in the intervening gaps and grouping gaps in the same region. This construction reverses refinement and has an inverse by interchanging the two colors with the cyclic offset. Equivalently the successor after edge $`j`$ is the edge leaving the preceding occurrence of vertex $`j+1`$ in its block. Write

```math
T(\pi)=\prod_{S\in K(\pi)}\tau(w_S).
```

For all noncrossing patterns other than a single opposite pair at length six,

```math
|M(\pi)-T(\pi)|\le(m-1)\delta.
```


To see this, if there are no repeated vertices the assertion is exact. Otherwise consider gaps between successive occurrences of a repeated vertex, with only singleton vertices in the interior. There are at least two such disjoint gaps. Indeed start with two complementary intervals between two successive occurrences. In either interval any other repeated vertex strictly inside has all its occurrences inside by noncrossing. Descend to an innermost gap, allowing intermediate occurrences of the original endpoint on the complementary arc. For $`m\le5`$ one gap thus has length at most two. The same holds at six unless the two gaps each have length three and exhaust the cycle, giving exactly the opposite pair.

Summing the free interior indices of a short gap gives a diagonal factor $`E(X)`$ for its edge word. The remaining rooted contraction has modulus at most one at every root index. To verify this, cut at the root and follow the walk. A first visit to another repeated vertex opens an excursion until its last visit. Each returning excursion acts by inserting the diagonal of a matrix product. Excursions inside one such interval nest or are disjoint by noncrossing. Iterated multiplication and diagonal extraction preserve the operator-norm bound one, as does taking a final diagonal entry. This also works when the root itself is revisited, by splitting at its visits.

Replacing the short factor by $`\tau(X)`$ therefore costs at most $`\delta`$ by Cauchy–Schwarz. Indeed $`AA=BB=I`$, $`BA=(AB)^\dagger`$, and $`E(B)=E(A)`$. This removes exactly a complementary cycle, stitching its endpoints together. Repeating proves the estimate. For an opposite pair in $`W`$, the two gap products instead give

```math
M(\pi)-T(\pi)=\tau(E(ABA)E(BAB))=:V
```

exactly. There are three such pairs.

## Inversion and the coefficient

Let $`\kappa`$ be defined recursively by $`\tau(w)=\sum_{\rho\in NC(m)}\prod_{S\in\rho}\kappa(w_S)`$. By complementary refinement,

```math
T(\pi)=\sum_{\sigma\in NC(m),\ \sigma\ge\pi}\ \prod_{S\in K(\sigma)}\kappa(w_S).
```

Indeed independently refining each complementary block gives precisely the partitions below $`K(\pi)`$. Invert the preceding identity and the unrestricted index identity on the noncrossing lattice, after subtracting crossing terms from the latter. At the discrete vertex pattern this compares $`C(w)`$ and $`\kappa(w)`$. All proper subwords give $`C(w)=\kappa(w)+O(\delta+\sqrt p)`$. At length six in $`W`$ each opposite pair covers the discrete partition and has Möbius coefficient $`-1`$. Thus

```math
C(W)=\kappa(W)-3V+O(\delta+\sqrt p).
```

Substituting in $`R`$ proves the theorem. All constants are uniform. For instance at each order the inversion error after removal of the stated correction is bounded by the absolute row sum of the inverse incidence matrix times $`5\delta+203\cdot16\sqrt p`$. The finitely many proper cumulants are bounded recursively from moments of modulus at most one, and the same holds for proper distinct sums by this estimate. A telescoping product gives the asserted uniform error.

## Infinite-chain sufficient condition

Suppose the invariant vectors of infinite homogeneous XXZ time evolution on the Hilbert space of the product trace are only the constants. This is an additional hypothesis. First, any fixed finite-time local word $`X`$ then has vanishing centered diagonal rms in the finite systems. Average its centered evolution over $`[0,T]`$. Energy diagonal extraction is unchanged and is contractive in trace norm of order two. For fixed $`T`$ the squared norm of this average tends to its bulk product-trace value. Indeed finite-range Lieb–Robinson locality lets one truncate uniformly on compact time intervals about the receding bulk site, eliminating the ends and the boundary field. On fixed supports the zero-magnetization trace converges to product trace by sampling without replacement, and all matrices used preserve magnetization. Finally send $`T`$ to infinity and apply the mean ergodic theorem. This controls the two diagonal tests and the triple variance at every fixed lag.

Second, with $`c_i(s)=(A(s)A)_{ii}`$ and $`f_T(s)=(1-|s|/T)_+/T`$,

```math
p\le \int f_T(s)D^{-1}\sum_i |c_i(s)|^2\,ds.
```

Indeed $`c_i`$ is a sum of phases with weights $`|A_{ij}|^2`$ and the triangular kernel has nonnegative Fourier transform with value one at zero. The terms with matching indices alone give $`p`$. Taking the chain limit first, the right side converges to the same triangular average of $`|\tau_\infty(A(s)A)|^2`$ by the preceding diagonal test and bounded convergence.

For clarity, time ergodicity here implies absence of nonconstant time eigenvectors. Any time eigenspace is spanned densely by projections of bounded local operators. These projections are Hilbert-space limits of phase-weighted time averages of uniformly bounded operators and hence are bounded elements of the trace von Neumann algebra (use a weakly convergent subnet). For a nonzero such eigenoperator $`X`$, both $`X^\dagger X`$ and $`XX^\dagger`$ are invariant and hence scalar, so $`X`$ is proportional to a unitary. Two bounded eigenoperators of the same frequency have scalar relative product. Thus the eigenspace is at most one dimensional. Spatial translation commutes with bulk time evolution and would act on it by a phase. But spatial translations are mixing on centered vectors by product-trace factorization on disjoint supports and density. This excludes a centered eigenvector.

The spectral measure of $`A`$ is therefore atomless. Integrating the triangular transform over two copies of this measure tends to zero by dominated convergence off the diagonal. Hence $`p\to0`$ too. This proof never requires convergence uniform in an increasing time window. Proving the stated bulk time hypothesis for this interaction, or directly controlling the smaller tests, remains open here.

## Verification

The script independently generates equality patterns, checks the complement and incidence identities, locates the exceptional leaves and tests the three opposite-pair contractions in a real involution model with nontrivial phases.

## Context and sources

The fourth-order numerical investigation in arXiv:2510.05887 motivates this problem. I derive the sixth-order correction without a statistical eigenvector ansatz. The thermodynamic implication uses the locality framework of arXiv:1103.1122.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11834) · [arXiv 2510.05887](https://arxiv.org/abs/2510.05887) · [arXiv 1103.1122](https://arxiv.org/abs/1103.1122)
