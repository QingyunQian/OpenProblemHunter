# PC-7125 · A scale constraint on sub-ion heating estimates in guide-field reconnection

**Partial result.** A consistency condition on length scales only. No instability, anisotropy reversal or heating efficiency has been established.

I withdraw the Suite 6C guide-field comparison because ion gyromotion is missing and the perpendicular moment was misidentified. I retain the necessary scale condition only.

## Withdrawal of the guide-field comparison

The archived 6C particle pusher in verify_all.py calls push_species on ions with a zero magnetic parameter. For the intended singly charged ions at mass ratio 25 and $\Omega_{ce}/\omega_{pe}=5$, one would have $\Omega_{ci}/\omega_{pe}=5/25=0.2=\omega_{pi}/\omega_{pe}$. Neglecting this rotation over several gyroperiods is uncontrolled. I withdraw the guide-field heating comparison entirely, including the proposed reversal and attribution of its magnitude. I have no converged magnetized-ion calculation.

There is also a diagnostic error independent of that omission. For a field along y, $T_\perp=(T_x+T_z)/2$ and $T_\parallel=T_y$. The old plot compared separate component maxima of x and y. Even a sign change of that difference would give no such inference about the two-component perpendicular temperature. A new test would need synchronous three-component moments, matched initial conditions, magnetized ions and a particle-number scan. The old 6D comparison supplies no zero-guide control or wavevector-resolved growth measurement.

## Scale filter

Keep the previous thermal-speed convention \(v_i^2=T_i/m_i\), \(\beta_e=2\mu_0 n T_e/B^2\), \(d_e^2=m_e/(\mu_0 n e^2)\), \(\rho_i=v_i m_i/(eB)\). At \(T_e/T_i=20\),
\[
(\rho_i/d_e)^2=1836\beta_e/40.
\]
Hence a nonempty \(d_e<\lambda<\rho_i\) requires \(\beta_e>40/1836\). For \(\lambda=3d_e\) the threshold is nine times higher. The PSP row at 0.1 has upper edge 2.142 and the coronal row at 0.01 has upper edge 0.677 in electron inertial units. Both rows are excluded. A sound gyroradius substitution would change the ordering behind the temperature estimate and is not made here.

At electron beta 1 the moderate 1 AU row is inside the interval. The old Eq. (10) scaling \([(\delta B/B)\lambda/\rho_i]^2\) at amplitude 0.05 gives 0.0004902 there. This is a model estimate. At fixed amplitude the ordering alone keeps this expression below the squared amplitude, so the values 0.00490 and 0.0490 obtained by mechanically continuing it to the two excluded rows cannot be used as bounds. No threshold for actual instability follows from this scale test.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007125/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14387#issuecomment-8230740419) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1892ea17a72e4441ca4ac27d50152e906a98b118/problems/plasma/PC-007125-guide-field-ion-acoustic-reconnection) · [Sources and checks](README.md)
