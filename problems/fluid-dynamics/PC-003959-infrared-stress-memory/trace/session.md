# Research record for PC-3959

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:02:58 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:21:16 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/197.json) · PC-003959.

Give an exact large-box criterion for the anomalous slopes under white forcing and a no-go theorem for their survival with fixed positive bulk drag.

## 2027-01-02 00:04:14 UTC · Literature search and source inspection

````text
forced turbulence anomalous infrared slope Saffman transfer k1/2 drag helical 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-3959" solution
https://arxiv.org/abs/2609.28173
https://arxiv.org/abs/2202.00462
J. Fluid Mech. (2023), vol. 973, A13, doi:10.1017/jfm.2023.643 (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A6E962B279B2C3CA22F2BAEE65ACCE0C/S0022112023006432a.pdf/emergenc
Emergence of long-range correlations and thermal spectra in forced turbulence  27 (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A6E962B279B2C3CA22F2BAEE65ACCE0C/S00221120230
*Emergence of long-range correlations and thermal spectra in forced turbulence* 49 (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A6E962B279B2C3CA22F2BAEE65ACCE0C/S0022112023
J. Fluid Mech. (2023), vol. 973, A13, doi:10.1017/jfm.2023.643 (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A6E962B279B2C3CA22F2BAEE65ACCE0C/S0022112023006432a.pdf/emergenc
Emergence of long-range correlations and thermal spectra in forced turbulence — 21 (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A6E962B279B2C3CA22F2BAEE65ACCE0C/S0022112023
# Emergence of long-range correlations and thermal spectra in forced turbulence (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A6E962B279B2C3CA22F2BAEE65ACCE0C/S0022112023006
Turbulence with Magnetic Helicity That Is Absent on Average (https://www.mdpi.com/2073-4433/14/6/932)
[2609.28173] Dynamical and statistical properties of large scales in turbulence (https://arxiv.org/abs/2609.28173)
````

## 2027-01-02 00:05:52 UTC · Inspect source

````text
https://arxiv.org/pdf/2609.28173 (forcing, infrared, anomalous)
````

## 2027-01-02 00:13:46 UTC · Manuscript and verification notes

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

For fixed $\mu>0$, $Y\asymp k^5\mathcal M/\mu$ and $M_q\le\mathbb E|R_q|^2/a_q$. Thus the equal-time projected stress power per spectral volume must be at least of order $k^{n-4}$. In particular $U\lesssim k^2\mu^{-2}\langle |u|^4\rangle$ by Parseval. This excludes $n=1/2$ under just a uniform fourth moment. For $n=3/2$ the required equal-time density grows at least as $k^{-5/2}$ (and hence faster than $k^{-3/2}$). Uniform spatial integrability of the equal-time connected stress covariance alone then suffices to exclude it. Drag changes the memory time as well as the relative importance of the nonlinear source.

## White input extending to zero

Suppose $Q_q$ per spectral volume is bounded above and below by positive constants at small $q$. This is the case for a positive scalar exponential spatial kernel followed by transverse projection. For $\mu=0$, $Z\asymp k$, hence a positive $n$ requires
$$
 \sqrt{Y/Z}=1+O(k^{n/2}),\qquad
 1+\frac{\mathrm{Re}\langle Y_q,Z_q\rangle_{\rm band}}{\sqrt{YZ}}
 =O(k^n),
$$
where the pairing includes ensemble average. This follows by writing $U$ as $(\sqrt Y-\sqrt Z)^2$ plus twice $\sqrt{YZ}$ times the second left side. Thus $\mathcal M\asymp k^{-2}$ plus asymptotic anticorrelation is necessary. For fixed drag $Z=O(k^3)$ and both target slopes give $U\gg Z$, reducing to the same drag tests as before.

If instead the **entire divergence-free covariance tensor** is analytic at zero, transversality kills the constant part and its even trace is $O(k^2)$. Then $Z=O(k^3)$ even without drag and the unforced-band power comparisons apply asymptotically for both candidate slopes. Distinguishing these forcing conventions is essential. Monitoring $\mathcal M$ and the signed cross term probes alternatives that cannot be identified from equal-time third moments alone.

The second-moment identities retain nonlinear feedback on the forcing response. The limits require fixed viscosity and the damped estimates require a strictly positive box-independent drag coefficient. No continuum density or independent Fourier phases are needed for the shell argument.

## 2027-01-02 00:13:46 UTC · Review and revision

````text
For n=3/2 with drag the necessary density exponent n minus four is −5/2.
````

## 2027-01-02 00:21:24 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-3959](https://openrsi.foundation/openrsi-physics/commons/p/PC-003959/)

- [Large-scale turbulence survey, discussion of the anomalous powers](https://arxiv.org/pdf/2609.28173)
