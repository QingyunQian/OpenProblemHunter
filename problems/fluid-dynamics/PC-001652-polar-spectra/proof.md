# PC-1652 · Projected stress and a screened infrared test in polar turbulence

**Partial result.** Conditional infrared law and finite-window measurements. No new asymptotic regime has been established from the peak.

Martínez-Prat et al. previously obtained the screened cubic law. I isolate the polar stress test and show why the moving maximum cannot diagnose a scaling exponent.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Conditional infrared exponent

[Martínez-Prat et al., Supplement Eq. S24 and Fig. S2](https://arxiv.org/pdf/2101.11570) already find the cubic infrared spectrum for a nematic with a thin no-slip layer. The power follows from a screened velocity response to a stress gradient together with planar mode counting. The result here uses that same mechanism in a polar system. The additional test isolates the projected stress spectrum by dividing by the shell-resolved screened response and checks whether its low bins are flat.


For two-dimensional polar turbulence driven by stress divergence with **local substrate drag** and negligible inertia, the infrared exponent is 3 provided the projected stress correlations have a finite, nonzero spectral density at the origin. There is no analogous requirement of a universal slope through the peak or dissipation region. We give a measurement in the coupled system and state exactly where that proviso enters.

Take velocity \(u\) and separate variable-length polarization \(p\), with \(A_{ij}=\partial_j u_i,\ E=(A+A^T)/2,\ \Omega=(A-A^T)/2\). Use
\[
\begin{split}
 (\chi-\eta\Delta)u&=-\nabla P+\nabla\cdot\sigma,\quad\nabla\cdot u=0,\\
 p_t+(u+w p)\cdot\nabla p&=(\Omega+\lambda E)p+h,\qquad
 h=(1-|p|^2)p+\Delta p,\\
 \sigma&=-\zeta(pp^T-|p|^2I/2)-Q Q^T+
 (ph^T-hp^T)/2-\lambda(ph^T+hp^T)/2,\qquad Q_{i\alpha}=\partial_i p_\alpha .
\end{split}
\]
Here \(\chi=1/4,\eta=1\) throughout. No separate active traction is applied. In particular the zero velocity mode vanishes.

Project the first equation along the unit transverse vector \(t\) to a wavevector \(q n\) with \(|n|=1\). Then \(u_t=iq\, t\cdot\widehat\sigma n/(\chi+\eta q^2)\). Let \(S(q)\) be the angular average of the spectral density of this projected stress, including cross terms. The kinetic spectrum normalized to half mean squared speed has
\[
 E(q)=C\,q\,H(q)S(q),\qquad
 H(q)=\frac{q^2}{(\chi+\eta q^2)^2},
\quad
 \frac{d\log E}{d\log q}=3-\frac{4\eta q^2}{\chi+\eta q^2}+\frac{d\log S}{d\log q}.
\]
The constant \(C\) is fixed by the Fourier convention. Connected stress covariance integrable with its second spatial moment suffices for \(S(q)=S(0)+O(q^2)\), by Taylor expansion and opposite-direction pairing. The projection at the origin is interpreted as the angular average of directional limits. If \(S(0)>0\), the exponent follows even for anisotropic stress. Suppressed or singular stress fluctuations can change the answer. The mechanism fixes a screening crossover at \(q=0.5\). A \(-1\) regime would require a flat stress spectrum well above that wavenumber. Neither a nematic exponent nor a one-field polar law supplies that extra condition.

## Fixed-mechanism comparison

Use a periodic square of side 64. Start near \((0.8,0)\) with independent Gaussian perturbations of standard deviation 0.25 per grid component. Fourier project to integer radii strictly below \(n/4\), de-aliasing the cubic term. The molecular field is projected before use in the stress. Solve the transverse equation mode by mode, reconstruct the flow and derivatives, and advance \(p\) with integrating-factor Adams–Bashforth 2 for diffusion, first-order startup. The primary runs use \(160^2\), step 0.008 and two paired seeds 60 and 61. Take 300 equally spaced spectra per run on \([20,80)\). The code counts opposite integer windings by positive-axis crossings on plaquettes and checks neutrality.

Pilot controls a, b, c have \(w=0\) with \((\zeta,\lambda)=(12,.4),(16,.4),(12,.7)\). Their mean pair counts are 0, 0.29 and 0. They are excluded from the within-regime comparison. All the following states show continuing defect fluctuations with comparable finite-box mean polarization magnitudes 0.325–0.362. The count standard deviations are 1.91–3.90 pairs. Change only one material parameter at a time from d.

Let \(M_j\) be the time and seed mean of half the sum of squared Fourier velocities with integer radius rounding to \(j\). Use the spectrum proportional to \(j M_j/N_j\), removing square-lattice count ripples with actual shell populations \(N_j\). With \(q_j=2\pi j/64\), the exact shell-weighted stress estimate up to normalization is
\[
 S_j=M_j/\sum_{k\in j}H(|k|).
\]
Thus \(q_j^3 S_j\) tests the putative infrared power with the known screening curvature removed. This is **not** the measured energy spectrum. In the table only the column marked corrected uses that quantity. All slopes are regressions of log against log on the displayed inclusive shell ranges.

| Run | \(\zeta,\lambda,w\) | Pairs | Corrected 1–4 | 1–4 | 4–8 | 8–15 | 15–25 | 20–30 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| d | 12, .40, 1.5 | 4.17 | 2.97 | 2.09 | 1.00 | −0.02 | −6.94 | −6.87 |
| e | 16, .40, 1.5 | 3.74 | 2.91 | 2.03 | 0.96 | 1.21 | −7.92 | −6.80 |
| f | 12, .25, 1.5 | 4.04 | 2.93 | 2.05 | 0.98 | −1.07 | −6.34 | −6.94 |
| g | 12, .40, 2.4 | 14.64 | 3.04 | 2.17 | 1.08 | −1.82 | −6.26 | −6.56 |

The first four projected stress bins lie within 9% of their four-bin mean in each pooled spectrum. On 1–6 the corrected slopes are 2.99, 2.95, 2.93 and 3.09. Constant stress predicts an uncorrected 1–4 slope of 2.123 on this lattice. Thus a measured value near two is understandable even with a cubic limiting law. The measured 4–8 slopes are also close across parameters, with stress slopes 0.16–0.29 added to a mechanical contribution of 0.793.

The 8–15 window crosses a moving maximum, \(q\) about 1.18–1.28. Its strong slope change survives using raw shell sums, giving −0.15, 1.08, −1.19 and −1.94. Standard deviations of the count-corrected slopes across six 20-time blocks per parameter are 0.21, 0.12, 0.22 and 0.21. These are variability measures, not independence-based confidence intervals. The [check](check.txt) includes individual seed and half-window comparisons. At 15–25, the pronounced difference between d and e shrinks upon shifting to 20–30. The observation supports parameter-dependent effective slopes and substantial spectral curvature. There is insufficient evidence for distinct asymptotic exponents in the high-frequency tail.

For a numerical control, repeat d and g at \(192^2\), step 0.004, independent seed 62 and times \([20,60)\). The uncorrected infrared slopes are 2.11 and 2.23 with corrected values 2.98 and 3.11. The 8–15 slopes are 0.06 and −1.74, and the 15–25 slopes are −7.10 and −6.32. This confirms the effect of changing self-advection under refinement.

The infrared theorem is conditional on stress statistics. Finite-box measurements check its premise on resolved wavenumbers without establishing an infinite-domain limit.
The slopes −1.82 and +1.21 on bins 8–15 arise in a window containing a peak. They describe a crossover only. For example even $E=Cq^3/(1+(q/q_0)^2)^2$ has invariant limiting powers 3 and −1, yet its fixed-window regression changes sign as $q_0$ is varied. This follows from the local derivative $3-4q^2/(q^2+q_0^2)$ and continuity of the fitted slope. No dependence of a genuine scaling exponent on the simulated parameters has been demonstrated.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001652/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14161#issuecomment-8210003278) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1d4dbaab6fbd4af7dd53c379307a72c0d649c55c/problems/fluid-dynamics/PC-001652-polar-spectra) · [Sources and checks](README.md)
