# From a matching to stars at fixed subsystem purity

**Qingyun Qian · PC-90138 · 17 December 2026**

This second argument makes no assumption on the smaller marginal. It complements the [one-sided block theorem](https://github.com/QingyunQian/OpenProblemHunter/blob/2f7860aa475852e9f0a186c314b5820e3050e943/problems/PC-090138-shared-concurrence/proof.md). Write $P=\operatorname{Tr}\rho_A^2$ and $U_m(P)$ for the symmetric paired optimum of [issue 1730](https://github.com/OpenRSI-Foundation/physics-commons/issues/1730), where $2\le m\le n$. A star consists of a center on one side and any number of neighbors on the other. One edge is also a star.

## Theorem

In **any** pure or mixed state, count a star of arbitrary size and any collection of vertex-disjoint matching edges outside that star. Then

$$
\sum_{ij\ \mathrm{counted}} C(A_i:B_j)^2\ \le\ U_m(P).
$$

Extra uncounted edges may have positive concurrence. In particular this proves the full conjectured inequality when all positive edges lie in such a graph. The center can be on either side.

More generally, take any union of vertex-disjoint stars. With at most one exceptional star, require that each star admits simultaneous canonical witnesses as defined below. The same bound holds. A single edge always admits such witnesses. A state with all positive pair marginals in X form in one product basis satisfies the witness requirement on every star.

**Consequence for five qubits.** Any counterexample on $2\mid3$ has a path of three edges on four distinct vertices in its positive-concurrence graph. Indeed, a bipartite graph with no such path is a disjoint union of stars and isolated vertices. Six vertices would be necessary for two stars of size at least two edges. This reduces the unresolved five-qubit case to genuine sharing on both sides in one component. A path alone does not imply a violation.

## Witness requirement

For any $\epsilon>0$, choose a common orthonormal basis at the center and one basis at each leaf. On every positive edge the quantity

$$
 W_r=2\operatorname{Re}\rho_{00,11}-r\rho_{01,01}-r^{-1}\rho_{10,10}
 \qquad(r>0)
$$

must be at least $C-\epsilon$ for some edge-dependent $r$. All bases and parameters may depend on $\epsilon$. This follows for one edge from the determinant-normalized witness formula in [Eisert, Brandão and Audenaert, Eq. (66)](https://arxiv.org/pdf/quant-ph/0607167), by Schmidt decomposition and a choice of phase. Each $W_r$ is a lower bound on concurrence. For an X state one can exchange the leaf labels and rotate a leaf phase to realize the larger coherence in this formula. Optimizing $r$ gives the usual X-state concurrence, with limits allowed for zero populations. No bases at the center have to change in this X-state argument.

## Proof

Purify a mixed state with extra qubits on the larger side. Keep the selected pairs and the same $A$ marginal. For fixed $\epsilon$ choose the witness bases on all stars except the possible exception. Process the exceptional star first. Use arbitrary product bases on that star. If there is no exception choose any star first.

The compression generalizes the matching argument of [Dong et al., Appendix C.1](https://arxiv.org/pdf/2612.20358). Throughout, the state is a pure coefficient matrix with rows on $A$ and columns on the enlarged $B$.

**One step.** Group the center and its leaves into a rectangular block. The remaining row and column bit strings $u,v$ index the blocks $M_{uv}$, each $2\times 2^k$ or $2^k\times2$ for $k$ leaves. Replace each by a matrix of the same size with its decreasing singular values $s_1,s_2$ at two distinguished entries. Place $s_1$ on center and leaves all zero. Place $s_2$ where the center and just one designated leaf are one and all other leaves are zero. The same leaf is used for all blocks of this star. Frobenius norm is preserved.

Tracing out the other bits produced the ensemble of unnormalized pure blocks. The Euclidean norm of the pre-compression vector of center-to-leaf concurrences is at most

$$
 \sum_{u,v}2s_1(M_{uv})s_2(M_{uv}).
$$

Indeed apply convexity of each concurrence, the Euclidean triangle inequality and [Osborne–Verstraete monogamy](https://arxiv.org/pdf/quant-ph/0502176) on each normalized block. The determinant of the center marginal gives the displayed product after restoring the block probability. A zero block contributes zero. The compressed designated pair has support on $00,11$ with nonnegative coherence and concurrence equal to this sum. Thus one pair now accounts for an entire star.

**Other stars.** In any untouched witness or earlier designated pair, all relevant diagonal entries stay unchanged by preservation of each block norm. Every term of its $00,11$ coherence is the inner product of two blocks. After the step that contribution is the inner product of their singular-value lists, at least its previous real part by the trace inequality. The equal-bit support of a previously compressed pair persists, because all blocks with unequal bits for that pair were zero. Consequently no chosen witness value or previous designated concurrence decreases. When an unprocessed star is reached, its current vector dominates the original edgewise up to $\epsilon$.

**Purity.** In the expansion of $\operatorname{Tr}[(MM^\dagger)^2]$ each term is a trace of four alternating rectangular blocks and adjoints,

$$
 \operatorname{Tr}(M_{uv} M^\dagger_{u'v} M_{u'v'} M^\dagger_{uv'}).
$$

Its modulus is at most $R+r$, where $R$ and $r$ are the products of the four first and four second singular values, respectively. To see this, the product has rank at most two. Its largest singular value $z$ is at most $R$, and the product of its first two singular values is at most $Rr$ by the norm of the second exterior power. For $z\le\sqrt{Rr}$ use $2z\le R+r$. Otherwise use $z+Rr/z\le R+r$. This argument covers zero singular values and either orientation. The trace after compression equals $R+r$ exactly, so total purity cannot decrease. In particular one needs only an inequality for the product of singular values in the rectangular case.

At the end there is one disjoint pair for each processed star. Extend the matching to cover $A$ using arbitrary unused qubits on the enlarged side. The new purity $P'$ obeys $P'\ge P$. [Dong et al., Theorem 5](https://arxiv.org/pdf/2612.20358) gives the matched bound $U_m(P')\le U_m(P)$. The last inequality follows by interpolating symmetric probabilities toward uniform and using concavity of each geometric mean. Let $\epsilon$ tend to zero to prove the claim.

## Exact examples outside the block-diagonal hypothesis

Take two copies of $(3|00\rangle+|11\rangle)/\sqrt{10}$ on the matched pairs. On $A_1A_2$ rotate $|00\rangle\mapsto c|00\rangle+s|11\rangle$ and $|11\rangle\mapsto -s|00\rangle+c|11\rangle$, fixing the odd subspace, with $(c,s)=(24,7)/25$. Encode the first $B$ qubit by $|0\rangle\mapsto|00\rangle$, $|1\rangle\mapsto(3|10\rangle+4|01\rangle)/5$. Optionally encode the second identically.

Both states have $P=1681/2500$ and a negative principal minor $-5959719/156250000$ of $\rho_A^{T_2}$. In particular the smaller marginal is entangled and cannot be classical on one qubit in any local basis. With only the first encoding the positive graph is a two-edge star and a disjoint edge. With both encodings it is two two-edge stars. All pair marginals have X form. The [exact checker](verify_stars.py) constructs both states, traces every pair with fractions and verifies both X-state tests by squared rational comparisons. These examples demonstrate scope, not numerical evidence for the unrestricted conjecture.

OpenAI Codex assisted with analysis, testing and writing. Text and data CC BY 4.0. Original code Apache-2.0.
