# PC-91635 · Strong superadditivity of output entropy roofs from qutrit coherence blocks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can entangled inputs lower the combined minimum output entropy of two qutrit-to-qutrit channels?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091635/)

**Partial result**

Two prescribed ratios in a pure-state decomposition suffice to prove strong superadditivity of the convex closure of output entropy for Schur-filtered channels with arbitrary diagonal preparation noise and for channels with a pair of coherent edges. The latter extends to a full triangle under a polynomial identity. Intrinsically, two nonzero off-diagonal blocks of rank one in the dual Choi matrix, with the third zero, suffice. The proof covers explicit qutrit pairs beyond phase and transposed-phase covariance, with nine necessary Kraus operators and strictly positive pure outputs.

Wu and Cao supply the two block entropy inequalities. The first-order scalar entropy estimates become bounds on a convex roof by preserving intensity ratios while splitting the first marginal. The unnormalized vectors need not be orthogonal and the preparation effects need not commute. Review #16453 discussed the original formulation and previous work.

For a channel $N$ let
$$
 \widehat S_N(\rho)=\min_{\rho=\sum_k t_k u_k u_k^*}
 \sum_k t_k S(N(u_k u_k^*))
$$
where the $u_k$ are unit vectors. This convex closure is at least the minimum output entropy. We prove
$$
 \widehat S_{\Phi\otimes\Psi}(\rho)\ge
 \widehat S_\Phi(\rho_1)+\widehat S_\Psi(\rho_2) \tag{1}
$$
for the following qutrit-output channels $\Phi$ and **every** finite-dimensional channel $\Psi$, with unrestricted joint input $\rho$ and its marginals $\rho_i$. Input dimension three for $\Phi$ is allowed throughout. Thus neither class can furnish a pair in the question. The stronger statement (1) also implies additivity of the Holevo capacity by entropy subadditivity applied to the average output.

## 1. Conditions in one output basis

The following descriptions use unnormalized vectors on the first input space. The noise terms are
$$
 W(X)=\sum_{i=1}^3\operatorname{Tr}(B_i X)E_{ii},\qquad B_i\succeq0 .
$$
They can involve noncommuting effects.

**A.** Let $A$ have rows $a_i^*$ and let $C$ be a positive semidefinite three-by-three matrix with unit diagonal. Take
$$
 \Phi(X)=C\odot (A X A^*)+W(X),\qquad A^* A+\sum_i B_i=I. \tag{2}
$$
Here $\odot$ denotes entrywise multiplication. The rows can be nonorthogonal or linearly dependent.

**B.** For each edge $\{i,j\}$ of a graph on the three output indices use a Kraus operator with only two rows,
$$
 K_{ij}=|i\rangle a_{ij}^*+|j\rangle a_{ji}^*,
 \qquad
 \Phi(X)=\sum_{\{i,j\}} K_{ij} X K_{ij}^*+W(X),\quad
 \sum_{\{i,j\}} K_{ij}^*K_{ij}+\sum_i B_i=I . \tag{3}
$$
With at most two edges there is **no further condition**. For three edges assume that for a real constant $\kappa>0$,
$$
 (a_{12}^*u)(a_{23}^*u)(a_{31}^*u)
 =-\kappa (a_{21}^*u)(a_{32}^*u)(a_{13}^*u)
 \quad\text{for all }u. \tag{4}
$$
This is a polynomial identity in the input coordinates. A zero row may always be absorbed into the noise together with the rest of its single-output Kraus term.

These conditions concern one factor only. The noise in (2) and (3) is prepared in the displayed output basis, with no common input basis for its effects required. Section 5 gives cases in both classes outside the covariant channel families of [2,3].

## 2. Reading two criteria off the channel itself

Form the positive block matrix $Q=[Q_{ij}]$ with $Q_{ij}=\Phi^*(E_{ij})$. This is the Choi matrix of the adjoint, so $\sum_i Q_{ii}=I$ and $\Phi(X)_{ij}=\operatorname{Tr}(X Q_{ji})$.

* If at most two of the three upper off-diagonal blocks are nonzero and each has rank one, (3) applies. Indeed, with edges $12,23$ eliminate the two leaves $1,3$. For a leaf $i$ factoring $Q_{i2}=u_i v_i^*$, positivity implies $u_i\in\operatorname{ran}Q_{ii}$. Rescale the two vectors reciprocally until $u_i^* Q_{ii}^{+} u_i=1$, where $+$ denotes the Moore–Penrose inverse. Then $Q_{ii}\succeq u_i u_i^*$ and $Q_{22}\succeq\sum_i v_i v_i^*$ by the Schur complement on the leaf supports. Take $a_{i2}=u_i$, $a_{2i}=v_i$ and the residual diagonal blocks as $B_i$. Missing edges are omitted.
* If for each $i$ the ranges of all $Q_{ij}$ with $j\ne i$ together span dimension at most one, (2) applies even with all three edges present. Choose a generating vector $a_i$ normalized as at a leaf, taking it zero at isolated vertices. Then $Q_{ij}=\gamma_{ij}a_i a_j^*$ for $i\ne j$. The matrix $\gamma$ completed with diagonal ones is positive semidefinite. Indeed on nonisolated vertices compress $Q$ to the vectors $Q_{ii}^{+}a_i$ in their respective blocks. These give diagonal entries one and off-diagonal entries $\gamma_{ij}$. Use $C=\overline\gamma$ and $B_i=Q_{ii}-a_i a_i^*$.

These are sufficient tests. For the second test the rank-one ranges must agree **at a vertex**, while the middle vectors for the first test may be independent.

## 3. Splitting a marginal while preserving two ratios

Let $\tau$ be a state. Given at most two real homogeneous linear equations on Hermitian matrices satisfied by $\tau$, it has a pure decomposition satisfying both equations term by term. Indeed, on a support of dimension $s\ge2$ the Hermitian space has real dimension $s^2>3$. Choose a nonzero direction there satisfying the two equations and having trace zero. Move in both directions to the endpoints of positivity. The original state is a convex combination of those states of smaller rank. Iterate.

For (2) set $p_i(\tau)=a_i^*\tau a_i$, $q_i(\tau)=\operatorname{Tr} B_i\tau$. Define
$$
 D(\tau)=\operatorname{diag}(\sqrt{p_i}) C
 \operatorname{diag}(\sqrt{p_i})+\operatorname{diag}(q_i). \tag{5}
$$
For pure $\tau$ this has the spectrum of $\Phi(\tau)$ by diagonal phase conjugation. Choose a pure decomposition of $\tau$ preserving the ratios $p_i:p_j$ by two real linear equations, using any positive $p_j(\tau)$ as anchor. If all vanish they vanish throughout the support. Thus the vector of intensities is proportional to its original value on each component, possibly with factor zero. Along this decomposition $D$ averages exactly, including the square roots in (5).

For (3) write $p_{ij}(\tau)=a_{ij}^*\tau a_{ij}$ on edges. Take
$$
 D(\tau)=\operatorname{diag}(q_i)+
 \sum_{\{i,j\}} d_{ij}d_{ij}^*,\qquad
 d_{ij}=\sqrt{p_{ij}}|i\rangle-\sqrt{p_{ji}}|j\rangle. \tag{6}
$$
Again for pure $\tau=uu^*$ the spectra agree. The two edge phases on a tree can be fixed by diagonal conjugation. On a full triangle the invariant product of oriented off-diagonal entries of $\Phi(uu^*)$ is nonpositive real by (4), the condition for making them all negative when nonzero. A zero entry breaks the cycle.

We need the two intensities on each edge to keep their ratio. If a reference intensity vanishes it remains zero throughout the support, so that edge contributes affinely anyway. For two remaining edges this takes at most two equations. In the case all six intensities are positive, unique factorization of the nonzero linear forms in (4) identifies the three on the left with the three on the right up to permutation and scalar multiples. It follows that
$$
 p_{12}(\omega)p_{23}(\omega)p_{31}(\omega)
 =\kappa^2 p_{21}(\omega)p_{32}(\omega)p_{13}(\omega) \tag{7}
$$
for **all** states $\omega$. To avoid any cancellation of zeros on pure components, consider the three ratios of linear functionals evaluated at the reference state, writing $c_{ij}=p_{ij}(\tau)/p_{ji}(\tau)$. Differentiating the logarithm of (7) at $\tau$ shows that the three real equations
$$
 p_{ij}(\omega)-c_{ij}p_{ji}(\omega)=0,\qquad ij=12,23,31
$$
are linearly dependent. In fact their left sides divided by $p_{ij}(\tau)$ sum to zero identically, by differentiating along $\tau+t\omega$ using homogeneity. Thus at most two equations suffice even on the triangle, and (6) averages exactly along the chosen decomposition.

In both classes entropy concavity now yields
$$
 S(D(\tau))\ \ge\ \widehat S_\Phi(\tau). \tag{8}
$$
Only this chosen decomposition is used. Global concavity of the square-root formula is unnecessary.

## 4. Joint inputs

It suffices to prove the lower bound on $S((\Phi\otimes\Psi)(|\xi\rangle\langle\xi|))$ for every unit joint vector $\xi$. Write $\tau,\nu$ for its marginals. Each row $a^*$ of a coherent filter produces a partner vector $x=(a^*\otimes I)\xi$ with squared norm $p=a^*\tau a$. Factor each $B_i$ into a sum of $b b^*$, producing additional such vectors with total squared norm $q_i$. Across both kinds of terms the weighted partner ensemble sums to $\nu$ by trace preservation, that is, $\sum_x xx^*=\nu$. Zero terms are omitted.

For (2) take $H_{ij}=\Psi(x_i x_j^*)$ for the coherent rows and $W_i$ the sums of $\Psi(xx^*)$ from the private rows at $i$. Then $H$ is positive semidefinite, the joint output is $C\odot H+\bigoplus_i W_i$ in blocks, and the scalar comparison in Wu [2, (3.4)] is precisely (5). That inequality gives
$$
 S(\mathrm{output})\ge S(D(\tau))+
 \sum_i p_i S(H_{ii}/p_i)+\sum_i q_i S(W_i/q_i).
$$
The last two sums are at least $\widehat S_\Psi(\nu)$ by entropy concavity in each private block and the partner ensemble above.

For (3) use a Stinespring isometry for $\Psi$ and reshape each partner image into a matrix $Y_x$, with output rows and environment columns. Then $Y_xY_y^*=\Psi(xy^*)$. Assemble a block array $Z$ with three rows and one column for each of the three possible pairs. For edge $\{i,j\}$ place $Y_{x_{ij}},Y_{x_{ji}}$ in rows $i,j$ of its column, using zero if the edge is absent. Add one private column for each row containing the horizontal concatenation of that row's noise matrices at that row only. Now $ZZ^*$ is the joint output. The signed comparison in [3, §5, (5)] has scalar Gram matrix exactly (6). That block inequality bounds the entropy below by $S(D(\tau))$ plus the sum over nonzero blocks $Z_e$ of
$$
 \|Z_e\|_{\rm HS}^2 S(Z_e Z_e^*/\|Z_e\|_{\rm HS}^2).
$$
As before the sum is at least $\widehat S_\Psi(\nu)$. Both uses of block inequalities allow different environment sizes, and changing logarithm base merely rescales them.

Applying (8) proves the bound for pure joint inputs. Apply it to each member of an optimal decomposition for the joint convex closure and use convexity of the two individual closures to obtain (1). In particular the minimum entropy is additive by the product upper bound. The argument also gives (1) for a complementary first channel, by using the complementary partner and equality of the two output entropies on pure inputs.

## 5. Full-rank examples outside both covariance families

Write $L=E_{12}+E_{21}$, $N=E_{23}+E_{32}$ and set
$$
 G_1=I/6+L/24,\quad G_2=I/3+N/24,\quad G_3=I/2-(L+N)/24,\qquad
 B_i=G_i/3 .
$$
All $G_i$ are positive definite by strict diagonal dominance and sum to $I$. The first two do not commute. With the resulting $W$, consider
$$
 \Phi_+(X)=\tfrac23 X+W(X),\qquad
 \Phi_-(X)=\tfrac13(\operatorname{Tr}(X)I-X^T)+W(X).
$$
The first is (2) with $A=\sqrt{2/3}\,I$ and $C$ all ones. For the second use the three matrices $(E_{ij}-E_{ji})/\sqrt3$ for $i<j$. Equation (4) holds with $\kappa=1$, since the two products have opposite signs and both use all input coordinates once.

The diagonal preparation term gives a positive definite Choi contribution and a strictly positive output on every input state. Thus both Choi ranks are nine. Neither channel is entanglement breaking. In output-input order partially transpose the unnormalized Choi matrix on the second system. For the first channel its expectation on the unit antisymmetric vector of indices $1,2$ is $-2/3+(1/6+1/3)/6<0$. For the second its expectation on the normalized maximally entangled vector is $-2/3+1/9<0$.

Finally both outputs on $I$ equal $2I/3+\operatorname{diag}(1/6,1/3,1/2)$, with distinct eigenvalues. In any basis representation of the covariant forms in [2, §4] or [3, §1], the output on $I$ is diagonal and all dual diagonal blocks commute. The simple spectrum fixes the output basis up to phases and permutations. But here the first dual diagonal block has a nonzero $12$ entry, whereas the second has unequal first two diagonal entries and off-diagonal support only on $23,32$. The $12$ entry of their commutator is the first block’s $12$ entry times the difference of the second block’s second and first diagonal entries. Thus the commutator remains nonzero after every input unitary change. This excludes both older covariance tests. The construction does not resolve arbitrary qutrit channels with general off-diagonal blocks.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091635/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15985)

[1] [Proposal #15985](https://github.com/OpenRSI-Foundation/physics-commons/issues/15985), [formulation review #16453](https://github.com/OpenRSI-Foundation/physics-commons/issues/16453) and Zhen and Wang, [Strong additivity of minimum output von Neumann entropy for all qubit-input channels](https://arxiv.org/pdf/2612.35180v1), §6.3 and supplemental material.

[2] Wu, [Classical communication over quantum channels](https://arxiv.org/pdf/2610.40585), Theorem 3.1, (3.4), and §§4–5 on phase covariance and the extraction of coherent Kraus terms.

[3] 曹皓玮, [#16183](https://github.com/OpenRSI-Foundation/physics-commons/issues/16183), [fixed proof §5](https://github.com/gitchw/physics-commons-contributions/blob/9e00a7ba106bf27b21d29602842ca84044f6ad9f/pc91635/proof.md) and [variational appendix](https://github.com/gitchw/physics-commons-contributions/blob/9e00a7ba106bf27b21d29602842ca84044f6ad9f/pc91635/reduction.md), signed entropy compression for three pair columns and three private columns.

## Prior work on this problem

[Cao #16183](https://github.com/OpenRSI-Foundation/physics-commons/issues/16183) gives the signed block comparison for the pair columns. Here the input rows can be nonorthogonal and the diagonal effects need not commute. The result controls the convex closure at specified marginals. [#16453](https://github.com/OpenRSI-Foundation/physics-commons/issues/16453) is my separate review of the formulation.
