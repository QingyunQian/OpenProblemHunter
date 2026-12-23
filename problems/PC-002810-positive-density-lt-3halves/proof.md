# PC-2810. A transfer at the semiclassical constant

This replaces the previous proof. The proposed whole-line determinant and threshold estimates in its Lemma 3 were invalid. In particular a level in one channel can hit a different threshold. I withdraw that lemma, the unequal-threshold spectral-shift claims, the old lifting argument and the previous subcritical estimates. No matrix extension is claimed.

## Statement

For a scalar defect in any $d\ge1$, I give the transfer from the sharp periodic theorem to the relative inequality for $\gamma\ge3/2$. I also prove an equivalence at the semiclassical constant whenever $`\gamma>1`$ and $p=\gamma+d/2\ge2$ (also $\gamma=1$ for $`d\ge2`$). The comparison concerns validity at that specific constant. It does not compute the relative constant when the vacuum constant is larger.

Let $V$ be real in $`L^2\cap L^p(\mathbb R^d)`$, spin multiplicity one. Set $H=-\Delta$, $K=H+V$, $`\mu>0`$ and

$$
B_p(\mu,V)=(\mu-V)_+^p-\mu^p+p\mu^{p-1}V,\qquad
C_{\gamma,d}=(4\pi)^{-d/2}\Gamma(1+\gamma)/\Gamma(1+p).
$$

The following are equivalent at fixed $`(\gamma,d)`$ in the stated range.

1. The ordinary whole-space Lieb–Thirring inequality holds with $`C_{\gamma,d}`$.
2. Its periodic version per unit volume holds with that coefficient.
3. For every such defect and every $`\mu>0`$ one has

$$
R_\gamma(\mu,V)\le C_{\gamma,d}\int B_p(\mu,V)\,dx .
$$

The equivalence of 1 and 2 is already Frank–Gontier–Lewin [FGL], Theorem 1.1. In particular the sharp periodic input for $\gamma\ge3/2$ follows from existing vacuum results. The point here is a rigorous relative transfer, including a one-sided limit uniform in boundary twist at each fixed level, an almost-everywhere interpretation in one dimension, and the reverse implication. This follows the reviewer's suggested route. No independent discovery of the periodic inequality is claimed.

## Definition and a trial core

Write $`P=1_{H\le t}`$ and $`P_V=1_{K\le t}`$. For $`t>0`$ take the negative of the relative energy of Frank–Lewin–Lieb–Seiringer [FLLS], Definition 2.2 and Theorem 4.1,

$$
R_1(t,V)=-\mathrm{Tr}_V((K-t)(P_V-P))=
\|(P_V-P)|K-t|^{1/2}\|_{\mathfrak S_2}^2.
$$

Thus the weight and the sign blocks of the relative trace are **perturbed**. With $`Q=P_V-P`$, its two positive contributions to $`R_1`$ are the traces of $`|K-t|^{1/2}P_V QP_V |K-t|^{1/2}`$ and $`-|K-t|^{1/2}(1-P_V)Q(1-P_V)|K-t|^{1/2}`$. No ordinary whole-space trace of the formal difference of the two Fermi seas is taken. For $t\le0$ use the ordinary $`\mathrm{Tr}(K-t)_-`$ with $`s_-=\max(-s,0)`$, allowing infinity at a single endpoint. For $`\gamma>1`$ use

$$
R_\gamma(\mu,V)=\gamma(\gamma-1)\int_{-\infty}^\mu
(\mu-t)^{\gamma-2}R_1(t,V)\,dt .
$$

This is the integrated relative-energy convention throughout.

For $d\ge2$ interpolation gives $V\in L^{1+d/2}\cap L^2$. For $d=1$ the extra Fourier condition (2.27) of [FLLS] holds for almost every $`t>0`$ for **each** $L^2$ potential. Indeed on $a\le t\le b$, $`0<a<b`$, its weight

$$
\frac{\sqrt t+|k|}{\sqrt t\, |k|}\log\frac{2\sqrt t+|k|}{|2\sqrt t-|k||}
$$

has bounded integral in $t$ uniformly in $k$. For $`|k|\le\sqrt a`$ expand the logarithm or use $`\log((1+x)/(1-x))\le 3x`$ for $0\le x\le1/2$. For $`|k|\ge4\sqrt b`$ use the same estimate with reciprocal ratio. In the intervening compact annulus substitute $s=2\sqrt t$ and integrate the logarithmic singularity over a bounded interval. Tonelli and Plancherel give the assertion by countable exhaustion. Thus Theorems 2.4 and 4.1 apply at almost every layer. We make no claim at exceptional individual levels for rough one-dimensional defects. Smooth compact defects satisfy the condition at every positive level.

At those levels the variational principle [FLLS, (4.2) and the opening of §4.2, Lemma 3.2] reads

$$
R_1(t,V)=\sup_Q\left[-\mathrm{Tr}_0((H-t)Q)-\int V\rho_Q\right],\qquad -P\le Q\le1-P.
$$

It suffices to take finite-rank trials with range in $H^1$, as in that finite-rank reduction. Here the free kinetic term uses the two free sign blocks, or equivalently the form trace on these trials. At negative levels this is the usual variational formula with $P=0$. For $`t<0`$ the negative spectrum of $K-t$ is discrete and finite by relative form compactness (approximate $V$ by bounded compact functions in $L^p$, $`p>d/2`$, and use Sobolev and local compactness).

For precision, split the span of the trial range into the span of its $P$ projections and the span of its $1-P$ projections. These orthogonal subspaces are in $H^1$. In an orthonormal basis of their sum retain the coefficient matrix of $Q$, including any off-diagonal blocks. Approximate each basis member in $H^1$ by inverse Fourier transforms of smooth compact functions strictly within its own momentum region. Cutting away the sphere and large momenta first costs arbitrarily little weighted $L^2$ mass. Restore orthonormality separately by inverse Gram square roots. Copying the matrix preserves both constraints because $P$ has the same block form and is reducing on the complement. All entries of the functional converge by form continuity, using $`H^1\hookrightarrow L^{2p/(p-1)}`$ and Hölder. This proves the smooth core assertion. The resulting supremum is lower semicontinuous in $V$ along $L^2\cap L^p$ convergence at common good levels. The core also gives a measurable representative in $t$ since every trial with a strict spectral margin stays admissible in a neighborhood of that level and its value varies continuously there.

## Twisted cells and the lower limit

First take $`V\in C_c^\infty`$ inside a centered cube of side $L$ and repeat with period $L$. Give the cube twist $`\theta\in[0,2\pi)^d`$ and let $`H_L`$ have frequencies $`k_n=(2\pi n+\theta)/L`$. Suppress the twist in the notation. Put $`P_L=1_{H_L\le t}`$. Ordinary finite spectral sums give

$$
D_L(t)=\mathrm{Tr}(H_L+V-t)_--\mathrm{Tr}(H_L-t)_-+\mathrm{Tr}(P_L V)\ge0.
$$

The last term uses finite rank. The inequality follows by testing the first variational problem with $`P_L`$. More generally $`D_L(t)`$ bounds from above the negative form trace of $`(H_L+V-t)Q_L`$ for each finite-rank trial with $`0\le P_L+Q_L\le1`$.

Fix $t$ and one smooth core trial from above. For each basis vector $f$ use the finite sum of normalized plane waves $`L^{-d/2}\exp(ik_n x)`$ with coefficients $`(2\pi/L)^{d/2}\widehat f(k_n)`$, with the unitary Fourier transform. All free signs are preserved. Shifted Riemann sums give convergence of the Gram and kinetic matrices to their continuum values uniformly over all twists. The reconstructed functions converge uniformly on the support of $V$, also uniformly in twist, by Fourier inversion and uniform continuity of the integrands on compact sets. Consequently the potential matrices converge. Correct the Gram matrices blockwise as before, an operation tending uniformly to the identity. Copy the same trial matrix, extended by zero on the orthogonal complement. These finite-cell trials are admissible even for twists with an eigenvalue at the cutoff. Hence

$$
\liminf_{L\to\infty}\inf_\theta D_L(t)\ \ge\ R_1(t,V).
$$

Indeed the left side dominates every fixed trial value before the supremum is taken. We need neither a uniform trial in $t$ nor a bound on the number of transverse channels.

## Exact cancellation before taking limits

Write $\langle\cdot\rangle$ for normalized twist average. Integrating $`D_L`$ with the layer kernel gives

$$
D_{L,\gamma}=\mathrm{Tr}(H_L+V-\mu)_-^\gamma
-\mathrm{Tr}(H_L-\mu)_-^\gamma+\gamma\,\mathrm{Tr}((H_L-\mu)_-^{\gamma-1}V).
$$

For $\gamma=1$ use $`D_L(\mu)`$ directly. Each calculation is a finite sum for a fixed cell, by the bounded potential and the upper energy cutoff. Tiling momentum space by the shifted frequency cubes gives exactly

$$
\langle\mathrm{Tr}(H_L-\mu)_-^\gamma\rangle=L^d C_{\gamma,d}\mu^p,\qquad
\langle\text{linear term}\rangle=p C_{\gamma,d}\mu^{p-1}\int V .
$$

For the second identity use the constant modulus squared $L^{-d}$ of every mode and differentiate the continuum phase-space integral. A possible boundary shell has twist measure zero. Apply [FGL, (1.4)–(1.5)] to $`V_{\rm per}-\mu`$, multiplying the per-volume result by $L^d$. With hypothesis 2, subtraction **at finite L** gives

$$
\langle D_{L,\gamma}\rangle\le C_{\gamma,d}\int B_p(\mu,V).
$$

The integrand vanishes off the defect. A larger leading constant would leave an extensive error. Fatou on twists and on the nonnegative layer integrand along integer $L\to\infty$ gives 3. For $\gamma=1$ only the twist integral is needed.

Take smooth compact $`V_j\to V`$ in both norms. The common regular levels for the countable family have full measure. The core lower semicontinuity and Fatou give the left-side lower bound on the liminf. The right sides converge by Hölder, since the derivative in $v$ of $`B_p`$ is bounded by $`C_p(\mu^{p-2}|v|+|v|^{p-1})`$. This proves 2 implies 3 for the asserted class, with the one-dimensional projection energy used almost everywhere inside the integral.

## Reverse direction and sharpness

For bounded compact $V$ the negative-level contribution alone dominates $`\mathrm{Tr}(H+V)_-^\gamma`$ in the limit inferior as $\mu\downarrow0$, by Fatou and the scalar layer identity. At $\gamma=1$ choose any finite orthonormal set of negative eigenstates of $K$. Project these states into $1-P$ at $t=\mu$, orthonormalize and take their projection as $Q$. The deleted free low-momentum part tends to zero in $H^1$ as $\mu\downarrow0$. Thus the functional tends to the sum of the selected negative eigenvalue magnitudes. Take the supremum over finite sets. Dominated convergence on the compact support gives $`\int V_-^p`$ on the right. Ordinary form approximation and testing finite orthonormal systems extend the vacuum bound to $L^p$ defects (it suffices to approximate the negative part, and use the min–max principle and Fatou on eigenvalues). Thus 3 implies 1. This argument also lower-bounds every admissible relative coefficient by the vacuum one. Since the semiclassical coefficient is necessary in vacuum by the large-box limit, it is sharp whenever 1 holds.

## References

- [FLLS, arXiv:1108.4246v2](https://arxiv.org/abs/1108.4246v2), Definitions 2.1 and 2.2, Theorems 2.3, 2.4 and 4.1, Lemma 3.2.
- [FGL, arXiv:2010.02981v2](https://arxiv.org/abs/2010.02981v2), Theorem 1.1 and (1.4)–(1.5).
- [Frank, arXiv:2007.09326v1](https://arxiv.org/abs/2007.09326v1), §5.11 and the sharp vacuum exponents reviewed there.
