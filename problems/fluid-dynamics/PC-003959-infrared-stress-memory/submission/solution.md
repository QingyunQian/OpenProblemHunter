# Infrared slopes require a specific divergence of the time-filtered Reynolds stress

PC-3959 · [Asymptotic fate of noninteger infrared energy spectra in forced 3D turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-003959/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For shell forcing at fixed viscosity, a dyadic slope n below the forcing band requires projected stress memory proportional to k^(n−2). Fixed linear drag rules out n=1/2 under a bounded fourth moment and forces a k^(−5/2) band-averaged stress density or worse for n=3/2. For spatially short-range white injection with nonzero limiting spectral density, either target slope instead requires near-perfect cancellation with the linear stochastic response.

The drag result concerns a bulk boundary surrogate. Uniform mixing is a sufficient condition, not assumed to hold in the reported DNS. Which required singularity or cancellation actually develops without drag remains open.

Give an exact large-box criterion for the anomalous slopes under white forcing and a no-go theorem for their survival with fixed positive bulk drag.

## An observable at the disputed scales

Normalize Fourier coefficients by box volume and energy by volume. Omit the mean, fix $\nu>0$, and write $a_q=\nu |q|^2+\mu$ with linear drag $\mu\ge0$. Work in a stationary finite Galerkin system, or a stationary solution with the stated finite second moments of the stresses. Define
$$
 R_q=-iP_q\widehat{u\otimes u}(q)\hat q,\quad
 M_q=\int_0^\infty e^{-a_qs}\operatorname{Re}\mathbb E[R_q(t)\cdot\overline{R_q(t-s)}]\,ds ,
$$
with $P_q$ the solenoidal projection and $\hat q=q/|q|$. This is a time-weighted, signed covariance. Integrating the mode from the infinite past gives
$$
 u_q=Z_q+Y_q,\quad
 Z_q=\int_{-\infty}^t e^{-a_q(t-s)}dW_q(s),\quad
 Y_q=|q|\int_0^\infty e^{-a_qs}R_q(t-s)\,ds .
$$
The input has covariance trace $Q_q$ per unit time. Itô isometry gives $\mathbb E|Z_q|^2=Q_q/(2a_q)$. Splitting the double integral for the other variance along its diagonal and integrating the smaller time first gives
$$
 \mathbb E|Y_q|^2= |q|^2 M_q/a_q .
$$
In particular $M_q\ge0$ despite possible sign changes in the integrand. White forcing does **not** imply independence of $Z,Y$.

For a band $k\le |q|<2k$, denote summed squared norms by $U,Z,Y$ respectively and define $\mathcal M=k^{-3}\sum M_q$. Consider sequences with $k\to0$ and $kL\to\infty$. A shell spectrum of exponent $n$ means $U\asymp k^{n+1}$, allowing bounded constants uniform along the sequence.

## No direct input in the band

Here $U=Y$. For $\mu=0$ one has exactly $\mathcal M=\nu U/k^3$. Thus the two putative exponents require respectively $k^{-3/2}$ and $k^{-1/2}$ memory. Spatial integrability of the full centered stress covariance uniformly integrable also in time rules out both. Indeed translation invariance bounds each coefficient covariance by the spatial absolute integral divided by volume, the projections cost bounded factors and the band contains $O((kL)^3)$ modes. No Taylor expansion in space is needed.

For fixed $\mu>0$, $Y\asymp k^5\mathcal M/\mu$ and $M_q\le\mathbb E|R_q|^2/a_q$. Thus the equal-time projected stress power per spectral volume must be at least of order $k^{n-4}$. In particular $U\lesssim k^2\mu^{-2}\langle |u|^4\rangle$ by Parseval. This excludes $n=1/2$ under just a uniform fourth moment. For $n=3/2$ the required equal-time density grows at least as $k^{-5/2}$. Uniform spatial integrability of the equal-time connected stress covariance alone then suffices to exclude it. Drag changes the memory time as well as the relative importance of the nonlinear source.

## White input extending to zero

Suppose $Q_q$ per spectral volume is bounded above and below by positive constants at small $q$. This is the case for a positive scalar exponential spatial kernel followed by transverse projection. For $\mu=0$, $Z\asymp k$, hence a positive $n$ requires
$$
 \sqrt{Y/Z}=1+O(k^{n/2}),\qquad
 1+\frac{\mathrm{Re}\langle Y_q,Z_q\rangle_{\rm band}}{\sqrt{YZ}}
 =O(k^n),
$$
where the pairing includes ensemble average. This follows by writing $U$ as $(\sqrt Y-\sqrt Z)^2$ plus twice $\sqrt{YZ}$ times the second left side. Thus $\mathcal M\asymp k^{-2}$ plus asymptotic anticorrelation is necessary. For fixed drag $Z=O(k^3)$ and both target slopes give $U\gg Z$, reducing to the same drag tests as before.

If instead the **entire divergence-free covariance tensor** is analytic at zero, transversality kills the constant part and its even trace is $O(k^2)$. Then $Z=O(k^3)$ even without drag and the unforced-band power comparisons apply asymptotically for both candidate slopes. Distinguishing these forcing conventions is essential. Monitoring $\mathcal M$ and the signed cross term probes alternatives that cannot be identified from equal-time third moments alone.

## Verification

The second-moment identities retain nonlinear feedback on the forcing response. The limits require fixed viscosity and the damped estimates require a strictly positive box-independent drag coefficient. No continuum density or independent Fourier phases are needed for the shell argument.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-3959](https://openrsi.foundation/openrsi-physics/commons/p/PC-003959/)

- [Large-scale turbulence survey, discussion of the anomalous powers](https://arxiv.org/pdf/2609.28173)
