# PC-5719 · An unforced tilted dipolar density test and the limits of a three-mode classifier

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5719) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9929#issuecomment-8159713022) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/86436ec3f8e61250c773dfbc998c573628934cb4/problems/PC-005719)

## Origin of the density

The old imposed optical patterns respond even without interactions. I withdraw those examples as tests of pattern formation and their classifications. This revision uses **no spatially patterned drive**. It tests an effective dimensionless trapped gas and includes a separate diagnostic for cases where the proposed three-mode classification fails.

On a periodic square of side 25 use a real field $\psi$, $n=\psi^2$, and minimize locally at fixed mass
$$
E=\int\left[\frac{|\nabla\psi|^2}2+V n+\frac12 n(F*n)+\frac{2c}5 n^{5/2}\right]d^2r,\quad
V=22(|r|/9)^6+0.015x^2,\quad c=3.
$$
For the quasi-2D Gaussian transverse profile, set $Q=|k|/\sqrt2$ in axial length units. Use the multiplier
$$
\widehat F=g_s+g_d[2+D(Q)(\tan^2\theta\, k_x^2/|k|^2-1)],\quad
D(Q)=3\sqrt\pi Q\,\mathrm{erfcx}(Q),\quad D(0)=0 .
$$
Indeed the transverse Gaussian average of $k_\parallel^2/(k_\parallel^2+k_z^2)$ is $\sqrt\pi Q\,\mathrm{erfcx}(Q)$, from integrating $\exp(-k_z^2/2)$, with $k_\parallel$ denoting the in-plane magnitude. Averaging $3(\hat d\cdot k)^2/|k|^2-1$ for $\hat d=(\sin\theta,0,\cos\theta)$ removes the cross term. Here $g_d=10$ is the perpendicular effective strength (the bare strength multiplied by $\cos^2\theta$); the angle comparison holds that effective strength fixed. This local repulsive correction and the trap are model choices. No experimental equation of state is inferred.

Initialize with $\sqrt{(1-V/24)_+}$ times 1% independent Gaussian noise, seed 4, normalized to the unperturbed mass. Use Fourier differentiation and preconditioned projected conjugate directions with energy-decreasing backtracking. The control keeps trap, noise, local correction, mass and $\widehat F(0)$ unchanged, replacing $(g_s,g_d)$ by $(g_s+20,0)$. The script prints initial and final energy per mass and the norm of the stationary residual divided by the field norm. Relaxations can end at distinct local structures. In particular the droplet orientation changes with the grid. These are neither global-minimum certificates nor a continuation of a single branch.

## Independent morphology checks

The following are from the 192 grid. Band RMS uses the real-space inverse transform retaining $1.9<|k|<3.6$, measured in the disk $r<4.5$ or annulus $6<r<8$. Each control column corresponds to that run with its nonlocal interaction removed.

|$g_s,\theta$ (radians)|central RMS|control|annular RMS|control|
|---|---:|---:|---:|---:|
|0.2, 0.04|0.818|0.016|0.700|0.026|
|0.2, 0.47|0.677|0.016|0.437|0.026|
|0.9, 0.04|0.126|0.016|0.280|0.026|
|1.3, 0.47|0.035|0.017|0.114|0.025|

For the first row, identify 5-by-5 pixel maxima of density above 1.8 inside radius 7.5. For each peak inside 4.5 with at least five neighbors at distances 1.8–3.45, take the modulus of the mean of $\exp(6i\phi)$ over bond directions. On grids 96, 144, 192 the qualifying counts are 13, 11, 12, with mean local sixfold order 0.706, 0.739, 0.772. The controls have no such peaks. For the second row, the angular second harmonic of the Fourier power in the band after a window $\exp[-(r/6)^4]$ has magnitude about 0.987 on all grids, against 0.004 for the control. This separates locally sixfold droplet order from a strongly oriented modulation. Rows three and four test peripheral and fading contrast. These measurements describe finite fields and do not measure phase coherence.

## Applying the original error test

On $r<4.5$ use the density smoothed with a unit-width Gaussian as the common envelope. Fit it times a quadratic background and three cosine/sine pairs with wave number 2.76, one along $y$, two at $\pm120^\circ$ to it. This fixed star is held across grids following exploratory spectral inspection. Write $C$ for the design and $P$ for selection of its last six coefficients. For pixel mismatch bounded by $\delta$, the complex amplitudes each have error at most $e=\delta\|PC^+\|_2$. The closure $B=\Re(u_1u_2u_3)$ has error at most $\prod(|u_j|+e)-\prod|u_j|$ by expansion. The residual norm is only a **lower bound** on an adequate total error budget. Taking it as $\delta$ gives the most optimistic test. Increasing $\delta$ cannot turn failure into success.

On the 192 grid the droplet case has amplitudes 0.208, 0.201, 0.152 and $B=0.00635$ against $e=1.156$ and closure allowance 2.41. The stripe-like case has amplitudes 0.912, 0.00691, 0.00691 but $e=0.323$, so the two side upper limits fail the 0.01 floor. The two weaker examples have main fitted amplitudes below their error allowances. **All four are unclassified by the three-mode rule on all three grids.** The independent morphology diagnostics cannot substitute for passing that rule. A three-mode global fit with this mismatch model is too conservative for these fields.

In the output the data rows give three amplitudes, closure, minimum amplitude error allowance, closure allowance, central and annular RMS and the decision. The controls alternate with the corresponding interacting examples. The earlier Landau interpolation is retained only as historical context and gives no independent validation of these densities.

## Scope of the conclusion

An effective trapped-gas diagnostic under explicit parameter choices. This does not classify the experimental transition, certify phase coherence or locate a thermodynamic phase boundary.

[Sources and reproduction](README.md)
