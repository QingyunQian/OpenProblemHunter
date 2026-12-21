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

## What comes from decision theory

The dual formula is known, even for a proper local von Neumann algebra. Indeed, set $q=\sum_j f_j^-$ using normal Jordan decompositions. Apply de la Salle, Proposition 10, (8) (preprint Proposition 7.1) to the normal positive forms $f_j+q$. Subtract $q$ from the optimal majorant. The objective shifts back by $q(1)$ since a POVM sums to one. This even gives a **normal** optimizer. The separation argument above is included to identify the family of signed tests needed for an instrument.

Matsumoto, Theorem 10 and (16), compares quantum experiments by classical decisions, with trace norms of signed mixtures in the binary case. Here a fixed table of target branch evaluations is tested against one accessible set of decisions. Taking positive and negative parts of the test forms and normalizing nonzero parts reproduces the signed-mixture structure. In general the norm is the predual norm on the available algebra. Łuczak, Theorem 6, gives a minimax identity and attaining strategy under compactness and loss regularity hypotheses. Our finite decisions fit that decision-theoretic setting. We claim no extension of the minimax or POVM duality theorems. The sharp criterion identifies *which* families to distinguish, namely all vector states from the minimal channel sectors restricted through $\beta$. Once these are identified the support condition is ordinary perfect discrimination. The new application below is a full-instrument exclusion for a specified field experiment.

## A compact two-site Klein–Gordon obstruction

**Claim.** Fix the coupling and the readout diamond below. For every $\eta>0$ there is an independent normal probe preparation and a normal binary instrument, with a realizable total channel and exactly realizable effects, such that every allowed readout has first-branch map error greater than $1/2-\eta$ in operator norm. The construction uses a processing region receiving a nonzero signal from the coupling. It allows all effects of its von Neumann algebra.

Work on $1+1$ dimensional Minkowski space in the product vacuum Fock representation of two mass-one real Klein–Gordon fields, with global system algebra $B(\mathcal H_S)$. Take $O=\{|t|+|x|<5\}$ and
$$
 \chi_i(t,x)=b(16t)b(16(x-x_i)),\quad
 x_1=-3,\quad x_2=3,\quad
 b(z)=\begin{cases}e^{-1/(1-z^2)}&|z|<1,\\0&\text{otherwise}.\end{cases}
$$
Add the symmetric off-diagonal multiplication $\rho=(\chi_1+\chi_2)/10$ to the diagonal Klein–Gordon operator. Write $K_i=\operatorname{supp}\chi_i$. Permit the entire free probe algebra in $R=\{|t-1|+|x+3|<1/6\}$. It lies in the out-region, strictly to the chronological future of $K_1$ and spacelike to $K_2$. Let $f(t,x)=\chi_2(t-1,x)$, also an out-region test. Its support is spacelike to both $K_1$ and $R$.

**Normality.** Classical evolution is symplectic by the conserved bilinear current for this real symmetric potential. In the free interaction picture use annihilation coordinates $(\omega^{1/2}\phi+i\omega^{-1/2}\dot\phi)/\sqrt2$ with $\omega(k)=\sqrt{1+k^2}$. Differentiating gives potential blocks multiplying these coordinates and their conjugates. Apart from phases, constants, and the species swap, their kernels are
$$
 \widehat\rho_t(k\pm p)/\sqrt{\omega(k)\omega(p)}.
$$
Both are Hilbert–Schmidt since for each $q$, $\int dk/(\omega(k)\omega(q-k))\le\int dk/(1+k^2)=\pi$ by Cauchy–Schwarz. Their Hilbert–Schmidt norms are time integrable by smooth compact support and Plancherel. The interaction evolution is bounded and differs from the identity by a Hilbert–Schmidt operator, by the integral equation and the exponential bound on the propagator. The inverse has the same property. Shale's theorem thus implements the scattering on Fock space, giving a normal automorphism. This particular estimate uses one spatial dimension.

**A nonzero transferred mode, without a perturbative remainder.** Denote free advanced propagation by $G$ and the coupled advanced solution for source $(f,0)$ by $(u,v)$. By the exchanged-field version of Fewster–Verch (5.1)–(5.2), or by applying the free operator to this solution, for $A=W_S(f)$
$$
 \Theta(A\otimes1)=W_S(f-\rho v)\otimes W_B(h),\quad h=-\rho u.
$$
These Weyl formulas follow by exponentiating the linear canonical transformation. All induced sources here are supported on $K_2$ by finite propagation. On $K_2$, $u=Gf-G(\rho v)$ and $v=-G(\rho u)$. The advanced kernel within the backwards light cone has value $J_0(\sqrt{\Delta t^2-\Delta x^2})/2$, zero outside. Indeed in null variables the series $\tfrac12\sum_{n\ge0}(-rs/4)^n/(n!)^2$ times the two step functions solves $(4\partial_r\partial_s+1)G=\delta(t)\delta(x)$, including the factor two from the Jacobian, for past-directed differences $r,s=\Delta t\pm\Delta x$ from source to observation taken positive into the past.

For pairs from $K_2$ and $\operatorname{supp} f$ all separations are timelike with time difference at most $9/8$. The alternating series gives $1/4\le G\le1/2$ there. On $K_2\times K_2$ the kernel has absolute value at most $1/2$. Hence for $F=\int f>0$,
$$
 F/4\le Gf\le F/2,\quad \|G\rho\|_{\infty\to\infty,K_2}\le a=1/1280,\quad
 \|u-Gf\|_\infty\le (F/2)a^2/(1-a^2).
$$
Thus $u>0$ throughout $K_2$. For the free symplectic pairing $s$, $|s(f,h)|=\int_{K_2}\rho u\,Gf>0$ since the retarded contribution vanishes there. Exchanging the two sites and two species gives the same nonzero transfer from a probe test in $R$ to the system. In particular the readout is not causally disconnected from the experiment. The vacuum mean of the transferred probe Weyl factor in this latter test is positive.

**Invisibility to every local measurement.** Let $U=W_B(cf)$, choosing real $c$ so that $U^*W_B(h)U=iW_B(h)$ by the nonzero pairing. Then $1\otimes U$ commutes with $\Theta(1\otimes b)$ for every $b$ in the allowed algebra. Indeed the backwards scattering of a Weyl generator from $R$ adds sources only in $K_1$, and the test $f$ is spacelike to both regions. Normality extends this to the generated algebra. Consequently conjugation of $\Theta(A\otimes b)$ by $1\otimes U$ or its inverse produces the phases $i$ or $-i$ respectively, also for nondiagonal effects. No product or independence across the two probe regions is used.

Let $\sigma_\pm(b)=\sigma_0(U^{\mp1} b U^{\pm1})$ for probe vacuum $\sigma_0$, and use the fixed preparation $\sigma=(\sigma_++\sigma_-)/2$. Denote by $C_\pm$ the total channels for $\sigma_\pm$. Prescribe $I_\pm=C_\pm/2$. These are normal CP, sum to $C_\sigma$, have effects $1/2$ times the identity, and satisfy the required spacelike channel identity by scattering locality. The effects and total channel are attained simultaneously by the coin readout. Yet for every allowed $b$,
$$
 L_\sigma(A,b)=0,\qquad
 I_+(A)=\tfrac i2 \sigma_0(W_B(h))W_S(f-\rho v).
$$
The vacuum characteristic function is strictly positive. The unitary input therefore gives a strictly positive map-norm obstruction. The same argument works after replacing $f$ in the system test by $\epsilon f$ with $\epsilon>0$, scaling $u,v,h$ by $\epsilon$ and using $c/\epsilon$ in the displacement. The lower bound tends to $1/2$ by regularity. The coin gives an upper bound $\|C_+-C_-\|/4\le1/2$, so the supremal scale is sharp for this family. The preparation varies with $\epsilon$, and no uniform energy budget is imposed. Each fixed member has finite displacement. An accessible external preparation flag or an enlarged readout could change this conclusion. The exclusion concerns the specified apparatus only.

## Sources

- [PC-3091](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3091)
- [Fewster and Verch, measurement in curved spacetimes](https://arxiv.org/abs/1810.06512)
- [Causality and realizability of local operations](https://arxiv.org/abs/2607.12976)
- [Measurement and preparation protocols](https://arxiv.org/abs/2508.21426)

- [de la Salle, Proposition 10, (8)](https://doi.org/10.5802/crmath.326), also [preprint, Proposition 7.1](https://arxiv.org/pdf/2103.14126)
- [Matsumoto, Theorem 10, (16)](https://arxiv.org/pdf/1012.2650v7)
- [Łuczak, Theorem 6](https://doi.org/10.1007/s11128-025-04924-1)
- [Shale's theorem, Warner, §12, Theorem 12.19](https://ncatlab.org/nlab/files/Warner-BosonicQFT.pdf#page=193)
