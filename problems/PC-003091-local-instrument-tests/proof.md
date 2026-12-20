# Exact dual tests for prescribed instruments with restricted Fewster-Verch readout

Qingyun Qian and Huai-Ming Yu

## Model

Fix a normal Fewster–Verch scheme before readout. Write $\mathcal M$ for the represented system algebra and $\mathcal B$ for the probe von Neumann algebra available in the permitted processing region. Suppose the probe preparation $\sigma$ is normal and independent, scattering $\Theta$ is a normal star isomorphism on the system and probe product, and the compact coupling and processing region satisfy the causal requirements of the scheme. Allow any finite POVM in $\mathcal B$. Put
$$
 L(A,b)=({\rm id}\otimes\sigma)\Theta(A\otimes b),\qquad C=L(\cdot,1).
$$
This notation also allows a normal unital CP map on the product in place of the last two operations combined. The question below is whether the proposed maps $I_j$ can be obtained simultaneously under these physical data.

## Readout-free criterion

Require $\sum I_j=C$. Independently for each $j$ choose any finite list of self-adjoint $A_{ji}$ in the system algebra and self-adjoint normal functionals $\omega_{ji}$. Define
$$
 t_j=\sum_i\omega_{ji}(I_j(A_{ji})),\qquad
 f_j(b)=\sum_i\omega_{ji}(L(A_{ji},b)).
$$
Then exact realization is equivalent to the following tests for every such list
$$
 \sum_j t_j\le \min\{\ell(1):\ell\in\mathcal B^*_{\rm sa},\quad\ell\ge f_j\ \text{for every }j\}.
$$
The dominator is allowed to be in the Banach dual. For two outcomes, using the prescribed sum, the equivalent scalar criterion is simply
$$
 |2t_1-f_1(1)|\le\|f_1\|_{\mathcal B_*}
$$
for every list on branch one. Violations are robust lower bounds on the discrepancy of the tested linear combinations. Taking only $A=1$ would test effects and can miss an impossibility.

**Proof.** The POVM set is compact in the product ultraweak topology by positivity, the common upper bound one and the closed sum constraint. Its image in maps with the pointwise ultraweak topology is compact convex by normality. A point outside it admits a strictly separating continuous real linear functional, with precisely the finite test form above on hermiticity-preserving maps. To evaluate its support function define $g(s)$ on positive $s$ as the supremum of $\sum f_j(b_j)$ over positive decompositions of $s$. It is concave, homogeneous and bounded in absolute value by $(\sum\|f_j\|)\|s\|$. On the open positive invertible cone it is continuous by local boundedness and concavity. The supporting hyperplane theorem at one gives a continuous supergradient $\ell$, with $\ell(1)=g(1)$ by homogeneity. Thus $\ell(s)\ge g(s)\ge f_j(s)$ on invertible positives and $\ell\ge f_j$ by continuity. Conversely every dominator bounds every feasible test. In the binary case $0\le b\le1$ means $2b-1$ runs over the self-adjoint unit ball. This gives the displayed norm test and proves sufficiency, including at equality.

## Sharp records and local supports

Represent $L(A,b)=V^*\pi(A)\beta(b)V$ by the normal Stinespring dilation of the product map. The two representations commute. Put $\mathcal H_0=\overline{\pi(\mathcal M)V\mathcal H}$ with projection $P_0$. On this space each branch of a CP decomposition of $C$ has a unique positive contraction $D_j$ in the commutant of the restricted system representation. Indeed on finite sums $\sum\pi(A_i)V\xi_i$ the form with entries $\langle\xi_i,I_j(A_i^*A_l)\xi_l\rangle$ lies between zero and the squared norm by CP domination. It defines the contraction, commuting by moving left multiplication across the form. Their sum is one. Consequently the required readout has compressions $P_0\beta(b_j)|_{\mathcal H_0}=D_j$.

Suppose the $D_j$ are projections. Define $s_j$ in $\mathcal B$ as the join of supports of the normal vector functionals of $\beta$ for vectors in $D_j\mathcal H_0$. Then the record is readable exactly iff $s_i s_j=0$ for $i\ne j$. Indeed a positive contraction with expectation one on unit vectors of the $j$th subspace acts there as identity and vanishes on the other subspaces. Its spectral projections at one and zero therefore dominate the respective supports. Conversely take $b_j=s_j$ and assign the unused complement to one outcome. In particular one faithful local vector functional excludes every nontrivial sharp refinement separating that vector from another nonzero sector.

For a finite illustration, a fair random choice between $I$ and $Z$ on a qubit has total channel $C(A)=(A+ZAZ)/2$. If the coin is inaccessible and the available probe independent, $L(A,b)=C(A)\sigma(b)$. The branches $A/2,ZAZ/2$ have the same effects as the realizable pair $C/2,C/2$. Taking $A=X$ and the plus-state functional gives $f_1=0,t_1=1/2$, violating the norm test. This is an illustration of the algebraic test, without assuming this toy apparatus is a field coupling.

## Causal composition and scope

For causally ordered independent probes with the usual scattering factorization and separate fixed readouts, the joint maps on a late observable are $I^{(1)}_j(I^{(2)}_k(A))$. This follows by slicing the later probe first since the earlier scattering acts trivially on that probe. Thus for prescribed single-stage and joint maps require the two stage tests and these equalities. For spacelike independent couplings admitting either order the two compositions must coincide. For a single joint readout in a common future instead, use the composite scattering and the actually accessible joint algebra in the first theorem. This avoids implicitly granting joint measurements to spatially separated readout stations. The result applies to linear and nonlinear couplings satisfying the normality assumptions. It does not give an intrinsic classification of all possible scattering data under variation of the coupling.

## Sources

- [PC-3091](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3091)
- [Fewster and Verch, measurement in curved spacetimes](https://arxiv.org/abs/1810.06512)
- [Causality and realizability of local operations](https://arxiv.org/abs/2607.12976)
- [Measurement and preparation protocols](https://arxiv.org/abs/2508.21426)
