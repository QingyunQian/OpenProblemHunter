# PC-10320 · What coherent nuclear J/ψ production can identify without a skewness or transfer prior

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nuclear parton distribution constraints from coherent J/ψ photoproduction](https://openrsi.foundation/openrsi-physics/commons/p/PC-010320/)

**Partial result**

Under unrestricted smooth double-distribution and transfer profiles I give a projection test and two ambiguities for coherent nuclear J/ψ data. Finite skewness or transfer sampling can leave forward shape variations invisible even with amplitude information. I have not extracted the surviving gluon and singlet combinations for experimental bins.

The results concern identification in collinear factorization with unrestricted smooth double-distribution and transfer profiles subject to support, parity, polynomiality and specified sum rules. This class is larger than a fit with a fixed nuclear form factor or a prescribed skewness relation. The result does not assign numerical errors to a chosen global fit or claim that every member of this relaxation is a nuclear wavefunction.

## Measured combinations

Use leading twist at a common input scale, with a fixed flavor and factorization scheme. Write the unpolarized nuclear amplitude, suppressing known normalizations, as
$$
 A=G_0+G_1+Q,\quad G_j=T_g^{(j)}\otimes H_g,\quad Q=T_\Sigma^{(1)}\otimes H_\Sigma .
$$
Here $H_g$ has forward limit $xg_A$ for positive $x$ and the C-even quark combination has limit $\sum_f(q_f+\bar q_f)_A$ with the corresponding coefficient convention. The gluon extension is even, the singlet odd in $x$. Nonsinglet flavor changes at fixed singlet are invisible to this approximation. Evolution back to the input basis must include quark–gluon mixing.

A real bin is $Y_i=\int d\mu_i\,A^\dagger W_i A$, with known positive semidefinite weights. A vector $A$ can include both photon directions. An incoherent flux sum is diagonal, while a coherent sum has off-diagonal entries. The three scalar terms at one energy are $|G|^2+|Q|^2+2\Re(G^* Q)$ with $G=G_0+G_1$. Cross sections per direction already unfolded with an external flux model have to carry its covariance. Two tag classes at a fixed rapidity separate two incoherent directional yields only when their two flux rows are independent. At zero rapidity in identical nuclei there is just one energy.

The exact first-order row on an input deformation $h$ is
$$
 J_i h=2\Re\int d\mu_i\, A^\dagger W_i\,T U h, \tag{1}
$$
where $U$ evolves the pair and $T$ includes both gluon orders and the singlet term. For independent fractional rescalings **at the hard scale**, a resolved single yield has logarithmic sensitivities
$$
 s_g=\frac{2\Re(A^*G)}{|A|^2},\quad s_\Sigma=2-s_g.
$$
In particular $|s_g|\le 2|G|/(|Q|-|G|)$ when $|G|<|Q|$. The suppression is of the summed gluon normalization direction. A change of *shape* can have a large $(T_g^{(0)}+T_g^{(1)})\otimes\delta H_g$ when $G$ is small. The coefficient is not a probability and can be negative. The near cancellation at the low scale in the oxygen calculation [2] is exactly the regime in which counting the LO square as independent information would give a wrong interpretation. At an amplitude zero the absolute row vanishes, leaving quadratic sensitivity, not an infinite logarithmic precision.

## Exact ambiguity even with energy and phase separation

At a finite list of distinct nonzero skewness magnitudes $\xi_1,\ldots,\xi_m$ suppose optimistically that the entire off-forward functions at those skewnesses were known. Use the double-distribution representation
$$
 H(x,\xi,t)=\int \delta(x-\beta-\xi\alpha)F(\beta,\alpha,t)\,d\beta\,d\alpha
$$
for additions to the GPD, leaving any separate highest-power term unchanged. Choose a smooth bump $B$ strictly inside $|\beta|+|\alpha|<1$, even in $\alpha$, with the appropriate parity in $\beta$ by reflection. Set
$$
 \delta F=\prod_{j=1}^m(\partial_\alpha^2-\xi_j^2\partial_\beta^2)B.
$$
Integration by parts gives
$$
 \delta H(x,\xi,t)=\prod_{j=1}^m(\xi^2-\xi_j^2)\partial_x^{2m}H_B(x,\xi,t). \tag{2}
$$
Every sampled function vanishes as a deformation, while its forward limit generally changes. The sign at zero is $(-1)^m$. Polynomiality follows directly by taking Mellin moments. The first $2m$ polynomial moments of the change vanish. One can choose a higher even derivative of the bump to retain more moments. Use support in two reflected subintervals away from zero to avoid division by zero for the gluon. Compact support also permits other finite linear conditions by taking combinations of bumps.

In particular on a small positive interval take $B=\phi(\beta)\rho(\alpha)$ there with $\int\rho=1$, reflected to the negative interval. Any test weight on that interval not a polynomial of degree below $2m$ in the distributional sense detects some $\phi^{(2m)}$. This follows from the definition of distributional derivative. Thus even a sub-bin integral with an interior edge is vulnerable, independently in either channel. The construction preserves forward positivity for small two-sided perturbations where the reference forward densities are strictly positive. Evolution is linear at fixed $\xi,t$, so a zero pair at a sampled skewness remains a zero pair at every scale. This is stronger than cancelling one hard kernel at one scale.

## Finite rapidity and momentum-transfer bins

Continuous smearing in $\xi$ makes the finite product (2) inapplicable. Here is a different result. Suppose the independent measured yields are finite in number, at physical transfers $t\le0$ with **no atom at zero**, as for finite transfer intervals. Assume arbitrary smooth transfer profiles, including multiplication of an allowed tangent deformation by $1-e^{bt}$, $b>0$. Impose homogeneous moment restrictions separately when needed. The hard convolution and evolution are at fixed $t$, with each component weighted at its own physical transfer. Assume finite interference integrals, including the absolute cross terms for a finite sum of directions. These assumptions also allow a finite stack of scale choices.

Let $J$ denote (1), $P$ take both forward limits at $\xi=t=0$, and $\mathcal V$ be the linear space of the allowed smooth additions. Then
$$
 J(\ker P)=J(\mathcal V).
$$
Indeed for each $h$, $(1-e^{bt})h$ has zero forward limit and its image tends to $Jh$ by dominated convergence as $b\to\infty$. The image of a linear subspace in a finite-dimensional data space is closed. Consequently **for every allowed forward change** $Ph$ there is $v$ with $Pv=Ph$ and $Jv=0$. No large limiting slope is needed for exact linear cancellation. Choose a finite basis from the image to solve for the compensator. Quantitative slope priors may, of course, exclude it.

Two exact conclusions follow.

1. Around any baseline, $H+\epsilon v$ and $H-\epsilon v$ give identical binned cross sections for every $\epsilon$ allowed by the model. Their difference in yields is exactly $2\epsilon Jv$ by quadraticity. The pair need not give the unperturbed yields.
2. At a fit where the derivative has full row rank after removal of redundant bins, choose zero-forward compensators $u_j$ whose columns form a basis of the data. Solve $Y(H+\epsilon h+\sum_j c_j u_j)=Y(H)$ near zero by the implicit function theorem. The fitted yields now stay **exactly fixed** and the forward change is exactly $\epsilon Ph$. At a rank singularity one must retain the quadratic terms.

This proof uses no assertion that the measured cross sections are insensitive to the nucleus. They constrain the off-forward interference integrals. The obstruction is the unrestricted transfer extrapolation to an ordinary PDF. Equation (2) remains relevant even if that extrapolation is fixed and skewness is sampled discretely.

## What a restricted analysis can quote

This is a prescription for a future fit. The rows of (1) have not been evaluated for measured bins with fixed PDF basis, scales and off-forward ansatz. Neither the rank after experimental cuts nor an error bar on a measured combination is determined here.

For specified PDF shapes and nuisance profiles whiten (1) with the experimental covariance. Write the resulting derivatives as $B$ for forward shape coefficients and $N$ for nuisance coefficients including flux, skewness, transfer and any *continuously parametrized* scale variations. At unit whitened residual, the local allowed shifts satisfy
$$
 \|(I-NN^+)B\,\delta f\|\le1.
$$
This is least squares after minimizing over nuisances. Exactly the row span of this projected matrix is linearly identifiable. For a contrast $l$ in that span its unit-error half-width is $\|[(I-NN^+)B]^{+\top} l\|$, by singular-value decomposition. A Gaussian nuisance penalty appends its precision square root as extra rows. For discrete scale prescriptions form a union of allowed regions, including shifts of their fitted centers, and quote the outer endpoints. A finite bound without priors requires identifiability in every retained prescription. A ratio subtracts the two log rows and can cancel a shared scale direction while also losing a common PDF direction.

Thus a quark-dominated sensitivity under a given forward ansatz and useful correlated nuclear ratios can both be genuine. The measurements alone do not select a unique small-$x$ forward gluon or sea shape. Any such statement must identify which restrictions defeat the two ambiguities above.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010320/)

- [EIC theory context](https://arxiv.org/abs/2305.14572)
- [NLO oxygen and lead calculation, especially scale and channel comparisons](https://arxiv.org/pdf/2210.16048)
- [Exclusive quarkonium photoproduction in nuclear UPCs](https://arxiv.org/abs/2308.06984)
- [Shadow GPDs in DVCS](https://arxiv.org/abs/2107.11312)
- [Example of a gluon-density extraction](https://arxiv.org/abs/2502.09063)

## Prior work on this problem

The cited NLO computations show large cancellations and the importance of the singlet at central rapidity. Forward-limit fits use extra assumptions. Earlier shadow-distribution work concerns convolution ambiguities. Here the fixed-skewness null functions change the forward distributions themselves and survive evolution, and a distinct argument treats integrated physical bins.
