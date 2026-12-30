# PC-7125 · Ion heating anisotropy reversal and a consistency test for sub-ion extrapolations

**Partial result.** The diagnostic is confined to the reported peak components and a scale consistency test. Neither convective starvation nor guide-field suppression of in-plane waves is inferred from Suite 6D.

This revision separates the component peaks, removes the low-beta extrapolation of Corollary 4 and retracts the asserted corroboration in the old Section 6.

## Component accounting

For the parallel drive with the field along y, use x as the measured perpendicular component. In the archived Suite 6C, changing the electron gyrofrequency from 0 to 5 gives peak pairs (0.04112, 0.10939) and (0.04311, 0.03511). Write \(D=\max_t T_x-\max_t T_y\). Its change is \(0.00199+0.07428\). Thus the parallel decrease accounts for 97.39% of the reversal measured by this contrast. The ratio of peaks changes from 0.376 to 1.228. Peaks need not coincide in time. This does not determine simultaneous anisotropy, net deposited heat or a causal effect of oblique power. Initial electrostatic energies also differ. The small perpendicular increase has no demonstrated convergence. The previous interpretation of Theorem 2B is withdrawn.

The old 6D run has neither an in-plane wave diagnostic nor a zero-guide control. It supplies no test of Theorem 3. Such a test would require matched drive and noise, a wavevector-resolved spectrum, and growth integrated over the measured residence time in each arm.

## Scale filter

Keep the previous thermal-speed convention \(v_i^2=T_i/m_i\), \(\beta_e=2\mu_0 n T_e/B^2\), \(d_e^2=m_e/(\mu_0 n e^2)\), \(\rho_i=v_i m_i/(eB)\). At \(T_e/T_i=20\),
\[
(\rho_i/d_e)^2=1836\beta_e/40.
\]
Hence a nonempty \(d_e<\lambda<\rho_i\) requires \(\beta_e>40/1836\). For \(\lambda=3d_e\) the threshold is nine times higher. The PSP row at 0.1 has upper edge 2.142 and the coronal row at 0.01 has upper edge 0.677 in electron inertial units. Both rows are excluded. A sound gyroradius substitution would change the ordering behind the temperature estimate and is not made here.

At electron beta 1 the moderate 1 AU row is inside the interval. The old Eq. (10) scaling \([(\delta B/B)\lambda/\rho_i]^2\) at amplitude 0.05 gives 0.0004902 there. This is a model estimate. At fixed amplitude the ordering alone keeps this expression below the squared amplitude, so the values 0.00490 and 0.0490 obtained by mechanically continuing it to the two excluded rows cannot be used as bounds. No threshold for actual instability follows from this scale test.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007125/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14387#issuecomment-8212575667) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ce23f4a8b58471724b852bfd2475b8f8c561afff/problems/plasma/PC-007125-guide-field-ion-acoustic-reconnection) · [Sources and checks](README.md)
