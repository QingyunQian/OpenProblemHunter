# PC-9565 · Rigidity of scalar half-sided translations and a time-band criterion

**Partial result.** Partial result on the scalar twist and exponentially decaying generalized free fields. It neither distinguishes graviton exchange by the infinite-N free argument nor reproduces fixed-impact-parameter spreading.

This extends the power ansatz using the Borchers relation. I retract the old Theorem 3 discriminator and restrict Eq. (13) and Theorem 4 as requested. The transverse logarithmic slope is given explicitly.

## An obstruction for scalar functional calculus, including non-power functions

Assume a standard pair $(M,\Omega)$ with nonzero positive generator $P$ annihilating $\Omega$ and $e^{iaP}Me^{-iaP}\subseteq M$ for $a\ge0$. Use the convention $\Delta^{-is}P\Delta^{is}=e^{2\pi s}P$. Consider replacing $P$ by $Q=f(P)$ for continuous nonnegative $f$ with $f(0)=0$. If the resulting group again acts half-sidedly for the same pair, **$f(p)=cp$ on $[0,\infty)$**, with $c\ge0$.

Indeed by the Borchers commutation theorem for a positive half-sided translation leaving the standard vector invariant, both generators have the same modular dilation law. The spectral mapping under all positive dilations forces the spectrum of $P$ to contain every positive real number, since it contains at least one. Functional calculus now yields
$$
 f(e^{2\pi s}P)=e^{2\pi s}f(P).
$$
Equality of continuous functions of $P$ implies equality pointwise on its spectrum, by spectral localization to bounded open intervals. Set $p=1$ and vary $s$. Conversely a nonnegative rescaling works. This proof imposes no separate homogeneity assumption on the proposed replacement.

In the positive-sign, spectator-controlled twist, commutation of the two copies of $M,M'$ requires $e^{ic p_B^\alpha P^\alpha}M e^{-ic p_B^\alpha P^\alpha}\subseteq M$ on spectator fibers. Here $c>0$ and the second translation generator also has the full positive half-line as spectrum. For each fixed commutator its matrix elements are continuous in the fiber parameter by strong continuity. Vanishing spectrally almost everywhere implies vanishing throughout its support. Varying $p_B$ therefore forces the half-sided property, impossible for $0<\alpha<1$. At $\alpha=1$ this obstruction disappears. This extends the former Corollary 1.1 but only within a scalar replacement of a translation. It says nothing about uniqueness of the interaction. The old Theorem 3 argument from vanishing connected four-point functions at infinite $N$ would apply just as well to graviton exchange at $j_0=2$. I withdraw that argument as a discriminator.

## Exponential spectral decay and time bands

For a single generalized free field let the symmetrized spectral weight $W$ be even, strictly positive almost everywhere and satisfy $\int W(\omega)e^{2a|\omega|}d\omega<\infty$ for some $a>0$. In the real one-particle space of Hermitian-symmetric functions with weight $W$, Fourier transforms of real tests supported in any nonempty open interval are dense. If $h$ is orthogonal to all such tests, the inverse transform of $\bar h W$ is analytic on $|\operatorname{Im} t|<a$ by Cauchy–Schwarz. Symmetry makes it real on the real axis, so real orthogonality implies vanishing on the interval (up to a Fourier convention reflection). Analytic continuation and Fourier uniqueness imply $h=0$. Thus in the regular CCR or CAR representation continuity gives the full time algebra on each band. This excludes a **proper time-band inclusion of this type**. Other algebras are not excluded.

For example for the assumed large-$q$ two-point shape $\cosh(\pi v t/\beta)^{-2\Delta}$, $\Delta>0$, KMS unshifting multiplies the symmetric-contour Fourier weight by $e^{\beta\omega/2}$ in the positive-frequency direction. Substitution $u=e^{2\pi v t/\beta}$ gives a constant times $|\Gamma(\Delta+i\beta\omega/(2\pi v))|^2$ before the shift. Stirling gives a polynomial times $\exp[-\beta(1/v-1)|\omega|/2]$ after symmetrization. The criterion applies for $0<v<1$ and this argument stops at $v=1$.

## Corrected scope of the old Eq. (13) and Theorem 4

Let $0<\alpha<1$. For a positive stable law with Laplace transform $\exp(-u^\alpha)$, continuation from $\Re u>0$ and dominated convergence at $u=-i\kappa s$ give
$$
 \int e^{i\kappa s x}\,d\mu_\alpha(x)
 =\exp[-(-i\kappa s)^\alpha].
$$
The law exists since $u^\alpha=\alpha\int_0^\infty(1-e^{-ux})x^{-1-\alpha}dx/\Gamma(1-\alpha)$ for $u>0$ by integration by parts. Finite cutoffs yield compound Poisson Laplace transforms and the continuous limit at zero gives the law. The identity applies to a prescribed pure-power eikonal, e.g. in a scalar model with no transverse momentum. It adds an independent distribution of couplings.

At fixed impact parameter, [Shenker and Stanford, Eqs. (70)–(71)](https://arxiv.org/pdf/1412.6087) instead contain transverse spreading. Fourier transforming the small-momentum Gaussian yields a factor proportional to $\rho^{-(d-1)}\exp[-|b|^2/(2\rho^2)]$ with $\rho^2=C\log(s/s_0)$. Its logarithmic derivative adds $-(d-1)/(2\log(s/s_0))+|b|^2/(2C\log^2(s/s_0))$ to the effective power. A fixed scale in the stable law cannot supply this factor. The homogeneous Fourier mode avoids this spreading factor at the phase level. Projecting an exponentiated amplitude need not commute with exponentiation. The former universal four-point and algebra-reconstruction claims are withdrawn.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009565/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13425#issuecomment-8203462363) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e6949b3f599b4e6dcc591c206f5ef9563efed651/problems/gravitation/PC-009565-algebraic-stringy-horizon-scrambling) · [Sources and checks](README.md)
