# PC-13707 | What a finite-radius sphere dictionary can and cannot reproduce

I give an exact boundary realization of the continued **round minisuperspace** amplitude, a positivity obstruction already on that family, and a test excluding a large class of extensions away from it. The realization is an auxiliary constrained quantum theory. It has no claim to the ultraviolet operator content of a microscopic dual.

## Target amplitude

Fix the canonical mixed no-boundary prescription with $\Lambda=3\lambda$ and $`Q=a_f^2`$. Suppress the common positive normalization of the action. The reduced Hamiltonian at unit densitized lapse is $-p^2-1+\lambda q$, with initial momentum $-i$. Evolution of the initial plane wave gives final momentum $-i-\lambda N$. Integrating its phase and fixing the value at $N=0$ gives, up to a source-independent factor,

$$
 W_\lambda(Q)=\int_{\Gamma_\lambda} dz\,
 \exp\left[\frac{i}{\hbar\lambda}
 \left(z^3/3+z-2i/3-\lambda Qz\right)\right],\qquad z=i+\lambda N.
$$

Use the analytically transported decay ends of the AdS prescription giving Ai at positive $\lambda$ as in [the simple-universe continuation](https://arxiv.org/abs/2105.12075). Equivalently fix the two ends at positive $\lambda$ about $\pi/6,5\pi/6$ and transport **back** on the specified parameter path, rotating by one third of the change of $\arg\lambda$ with no extra winding. The latter description fixes a branch without making an assertion about other AdS cycles. At $`\lambda>0`$ rescaling yields
$`W=C_\lambda\,{\rm Ai}((1-\lambda Q)/(\hbar\lambda)^{2/3})`$.
All results below concern the amplitude itself, including interference, at a finite cutoff.

## Boundary prescription and measure

On a connected closed three-manifold with metric $\gamma$ of positive scalar curvature $R$ introduce the two local source densities

$$
 d\mu=\frac{d{\rm vol}_\gamma}{2\pi^2}(R/6)^{3/2},\qquad
 d\nu=\frac{6}{R}d\mu .
$$

Use a complex scalar $z$ with the constraint $dz=0$. Formally a two-form multiplier imposes this via $\int B\wedge dz$. To give an unambiguous quantum definition, subdivide into cells with one variable $`z_v`$ per cell. Use the same simple contour for every variable. For every edge of a spanning tree of the dual graph insert $`\delta_\Gamma(z_v,z_w)`$ normalized by $`\int dz_v\,\delta_\Gamma(z_v,z_w)F(z_v)=F(z_w)`$. This fixes the redundant delta functions of the local equality constraints. Weight by the product over cells of

$$
 \exp\left\{\frac{i}{\hbar\lambda}
 \left[\mu_v(z_v^3/3+z_v-2i/3)-\lambda\nu_v z_v\right]\right\},
$$

where the source integrals are taken on that cell. The measure remaining at the root is $dz$. Collapse the tree from the leaves. Every tree and refinement gives the same integral with coefficients $\int d\mu,\int d\nu$, so this defines the continuum generating functional with no assumed functional determinant. Insertions of a source for $z$ are defined by the same rule. The constraint has only a constant degree of freedom on each connected component.

On $`(S^3,Q\,d\Omega_3^2)`$ the two integrals are **exactly** $1,Q$. Hence $`Z_\lambda[\gamma]=W_\lambda(Q)`$, and e.g. $`i\hbar\,\partial_Q\log Z=\langle z\rangle`$ away from zeros. The equality commutes with continuation since the final finite integral has cubic decay uniformly along locally transported ends. The model is complex and the cycle is part of its definition. No radius-dependent coefficient of a saddle has been inserted by hand.

## Failure of ordinary positive gluing

Suppose instead one asks for a reflection-positive theory at real reflection-invariant sources, with the round partition function given by gluing a hemisphere state to its adjoint. Assume the state has finite nonzero norm for every regular radius and permit any nonsingular multiplicative local counterterm $`e^{F[\gamma]}`$. The partition function before the counterterm is a squared norm. The target has infinitely many zeros at

$$
 Q_j=(1+(\hbar\lambda)^{2/3}|a_j|)/\lambda,\qquad {\rm Ai}(a_j)=0,\quad a_j<0 .
$$

They are simple by uniqueness for the Airy equation. A finite nonzero counterterm cannot remove them. Even allowing a null state at isolated radii fails if the norm squared is differentiable, since a nonnegative differentiable function has zero derivative at any interior zero. This also excludes an everywhere regular complex phase counterterm. The test does not constrain complex sources which are not mapped to their adjoints or a prescription for just one expanding branch.

## Failure of any finite list of integrated local sources

Suppose a putative extension factors as $`e^{F_{\rm loc}}f(I_1,\ldots,I_k)`$ with smooth $f$ and each $`I_j`$ an integrated diffeomorphism-invariant local scalar of finite derivative order. At the round metric its first variation is a constant multiple of the integrated trace by isometry invariance. Thus in transverse traceless (TT) directions the Hessian of $\log Z$ away from zeros is entirely contact. In particular it vanishes for variations in disjoint regions. This applies to the model above and survives arbitrary finite local counterterms.

Already on a smooth Euclidean cap where one saddle dominates, the Einstein quadratic TT response has a nonlocal principal symbol. In inward normal distance $u$, freeze the metric in a boundary patch. For tangential covector $p$ the principal TT equation is $`(\partial_u^2-|p|_\gamma^2)h=0`$. The regular interior solution has boundary layer $`e^{-|p|_\gamma u}h(0)`$; curvature enters at lower order under $`u\mapsto |p|_\gamma u`$. Its outward momentum has a nonzero term proportional to $`|p|_\gamma h(0)`$ from the Einstein kinetic term. A parity-even local metric Hessian cannot have this symbol. In particular on a fixed TT polarization along a line in momentum space, the symbol is even and linear in absolute frequency, impossible for a polynomial. This check can be made on the AdS side before continuation, or on the subcritical small cap. The discrepancy already at tree order rules out such a dictionary on an open metric neighborhood in the semiclassical expansion.

This leaves room for a genuine nonlocal metric response from propagating boundary degrees of freedom and for complex or doubled descriptions. For comparison see [finite-cutoff sphere flow](https://arxiv.org/abs/1902.10893), [holographic no-boundary measure](https://arxiv.org/abs/1111.6090) and [continuation and Stokes data](https://arxiv.org/abs/2609.10677).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
