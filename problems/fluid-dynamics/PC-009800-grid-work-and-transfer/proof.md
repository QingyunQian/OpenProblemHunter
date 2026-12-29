# A forcing-scale bump and a transport bottleneck are different measurements

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result

The direct grid source **does** overwhelm export to larger nonuniform scales during weakly damped arrest in this experiment. But the band grows even in a second regime where that export exceeds direct work. Moreover, the largest *spectral excess* occurs after switching off the obstacles and imposing phase pulses. The pulses do almost no positive work directly on that incompressible band. Energy arrives through the mean flow and other terms. Thus a snapshot excess is not diagnostic of excessive vortex injection, and testing spectral continuity is a separate step.

## Experiment

In units of the reference healing length, sound speed and background density, solve on a periodic square of side 64
$$
 \dot\psi=-(i+\gamma)H\psi,\quad
 H=-\nabla^2/2+V+|\psi|^2-1.
$$
Use a row at $x=32$ of one or two equally spaced obstacles. Each period contains a Gaussian of peak 10, $1/e^2$ radius $\sqrt8$, evaluated by nearest image. The geometric forcing estimate $k_f=\pi/\sqrt8$ is 1.11 as in [Reeves et al.](https://arxiv.org/abs/1209.5824). The numerical box, height and arrest interval differ. Initialize from 600 relaxing split steps of 0.04 without the flow, then add phase $2\pi m x/64$ with winding $m=8$ (speed 0.7854) or 4 and Gaussian phase noise of rms 0.002, seed 510. An obstacle fixed in this frame arrests the moving fluid. This is a transient grid experiment.

Use complex Fourier collocation, $128^2$ and time step 0.04, with $160^2$ and 0.02 checks. The kinetic propagator is diagonal. In each half potential step at fixed $a=V-1$ the density solves $\dot\rho=-2\gamma(a+\rho)\rho$. The solution has denominator $1+\rho(0)(1-e^{-2\gamma a t})/a$. Its log also gives the integrated nonlinear phase. In interventions remove the grid at time 50, either alone or with phase multiplications $\exp[-0.15 i\cos(22\pi y/64)]$ at times 50,55,...,75. Before intervention the states coincide.

## A closed projected budget

For stable differentiation near moving zeros set $d=\sqrt{|\psi|^2+\epsilon^2}$, $q=\Im(\bar\psi\nabla\psi)/d$, $v=q/d$, with $\epsilon=0.06$. The **spectra and continuity test** use the original $\epsilon=0$ density-weighted velocity. Compute the Fourier transverse projection $I$ and longitudinal complement $C$. Real-field derivative wavevectors have zero Nyquist component along each Nyquist axis. At zero derivative vector keep both components in $I$. Split $I$ into uniform $Z$, nonzero low $L$ below 0.8, band $B$ from 0.8 to below 1.4 and high $H'$ above it. The mask radii use the full physical wavenumbers. Write $b=I_B$ and $E_B=\langle b,b\rangle/2$, with the real spatial integral as inner product.

For a complex right-hand side $g$ its exact instantaneous work in this collocation model is
$$
 W(g)=\left\langle b,
 \frac{\Im(\bar g\nabla\psi+\bar\psi\nabla g)}{d}
      -q\frac{\Re(\bar\psi g)}{d^2}\right\rangle.
$$
This follows by differentiating the norm and using self-adjoint idempotent projection. Evaluate separately on the kinetic, potential, interaction and damping terms. Write the last three works as $V_B,P_B,G_B$. Potential work is direct forcing of the projected field, including the density depression around obstacles. It is not energy per counted vortex times the creation rate. The static potential need not inject total Hamiltonian energy.

Use skew advection $Aq=-[v\cdot\nabla q+\nabla\cdot(vq)]/2$, with divergence on the advecting index. This is the advective part for the square-root density weight where the hydrodynamic description is smooth, by the continuity equation. For each component $q_j$ define $T_j=\langle b,Aq_j\rangle=-\langle Ab,q_j\rangle$. Periodicity and the skew differentiation matrix make this pairwise antisymmetric **even on the grid**. Thus $T_B=0$ and positive $T_L$ means transfer **from** lower modes. Define $R=W(i\nabla^2\psi/2)-\sum_j T_j$. The diagnostic is
$$
 \dot E_B=V_B+T_Z+T_L+T_{H'}+T_C+R+P_B+G_B.
$$
$T_C$ is exchange with the longitudinal velocity via advection. $R$ retains dispersive stress, core regularization and discrete product-rule errors. Assigning it all to sound would be unwarranted. $G_B$ need not be negative in a given projection. The continuum interaction term is longitudinal for this regularization. The implementation measures its small discrete leakage. Check the sum against endpoint changes using 0.2-spaced trapezoids and add the exact before/after energy jump at each pulse to $V_B$.

| Protocol | $\Delta E_B$ | $V_B$ | $T_Z$ | $T_L$ | $T_{H'}$ | $T_C$ | $R$ | $G_B$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Grid .0009 | 8.15 | 13.75 | −4.63 | +0.65 | −3.29 | −1.10 | +2.88 | −0.11 |
| Grid .009 | 3.65 | 10.18 | +7.94 | −11.53 | −4.37 | −2.31 | +3.86 | −0.13 |
| Grid .03 | 5.63 | 8.04 | −3.55 | +0.03 | −2.05 | −1.03 | +2.50 | +1.69 |
| Two obstacles .0009 | 14.61 | 29.32 | −2.74 | −7.93 | −13.36 | −3.92 | +13.39 | −0.21 |
| Half speed .0009 | 1.75 | 2.36 | −0.63 | +0.83 | −0.78 | −0.55 | +0.53 | −0.004 |
| Off .0009 | 2.01 | 0 | +3.42 | −3.10 | +4.34 | +0.74 | −3.13 | −0.13 |
| Off .009 | 0.75 | 0 | +7.02 | −6.56 | −4.77 | +1.37 | +3.87 | −0.19 |
| Pulses .0009 | 33.39 | −0.12 | +26.42 | +5.47 | −15.07 | +4.97 | +12.48 | −1.58 |
| Pulses .009 | 7.86 | −0.02 | +17.06 | −1.67 | −8.55 | +3.19 | +3.94 | −6.36 |

Grid rows integrate times 20–80, interventions 50–80. $|P_B|<0.031$ in the displayed rows. The endpoint minus integrated derivative is below 0.04 in magnitude for continuous grids, about −0.126 for weak-damping removal and +0.80 and +0.265 for pulsing. These are time quadrature and splitting diagnostics, not rigorous continuum error bars. At weak damping over the matched 50–80 interval the grid-on band gains 5.72 versus 2.01 off. At .009 the corresponding numbers are 0.93 and 0.75. Changing the low cutoff changes the specific flux. Narrowing the band to [0.9,1.3) still gives opposite $T_L$ signs (+4.09 versus −7.95) at the two dampings. The sign near zero for .03 should not be interpreted.

## Continuity and local pairs

Test a radial law $E(k)=A k^{-p}$ by dividing the unregularized energy in an annulus by
$$
 \frac{(\Delta k)^2}{2\pi}\sum_{\rm annulus} k^{-p-1}.
$$
This uses the actual number of Fourier modes per annulus. Denote the resulting coefficients by $I_*$ on [0.25,0.65) and $B_*$ on [0.8,1.4) for $p=5/3$, and $U_*$ on [2.5,4) for $p=3$. Compare time averages. A large $B_*/I_*$ signals excess above the extrapolated IR law. A value near unity does not establish an inertial range.

**Normalization check.** With energy $\int|q|^2/2$ and unitary two-dimensional Fourier transform, a radial unit vortex has
$$
 |\hat q|=\frac{\sqrt{n_0}}{k}\left|\int_0^\infty J_0(kr)\chi'(r)\,dr\right|,
 \qquad E(k)=\pi k|\hat q|^2 .
$$
Indeed the angular integral gives a **single transverse vector** along $\hat z\times\hat k$ with radial integral of $\chi J_1$. Integration by parts gives the formula (use convergence damping at infinity). The Cartesian projections carry sine and cosine factors whose squared sum is one. This also gives the annular point-vortex energy $\pi n_0\,d\log r$. Thus the asymptotic per-core coefficient in this convention is $\pi n_0\Lambda^2$ with core slope $\Lambda=0.8249$. The printed $2\pi$ scale in [Bradley and Anderson, Eqs. (34)–(41)](https://arxiv.org/abs/1204.1103) would double that coefficient if used directly with this half-norm energy. The code checks the angular normalization with $\chi'=a e^{-ar}$. An additional empirical ratio below cancels any common factor.

Count phase-winding plaquettes outside mean obstacle height 0.25. Recursively remove mutually nearest opposite pairs, then count as clustered those remaining vortices having a like-signed partner closer than either's nearest opposite. Use periodic distances. Define
$$
 M=\pi\Lambda^2\langle\bar\rho N_c\rangle,\quad
 f=\langle\bar\rho N_c\rangle/\langle\bar\rho N\rangle.
$$
Here the time-dependent box density is a proxy for background density. $I_*/M$ tests the cluster-rescaled matching estimate. $I_*/(fU_*)$ instead uses the measured UV coefficient. The latter is a finite-band test and does not assume a resolved asymptotic tail. As a separate dipole diagnostic retain only identified pair cross terms in the dilute-vortex structure factor at $k_f$. The fractional correction to the uncorrelated $N$ term is $-2\langle\sum_{\rm pairs}J_0(k_f d_{ij})\rangle/\langle N\rangle$, since the two windings have opposite signs. Other pair correlations, pinned circulation and waves are not represented by this proxy.

| Protocol | $B_*/I_*$ | $I_*/M$ | $I_*/(fU_*)$ | dipole correction |
|---|---:|---:|---:|---:|
| Grid .0009 | 0.741 | 1.522 | 1.944 | −0.056 |
| Grid .009 | 0.742 | 1.233 | 1.722 | −0.013 |
| Grid .03 | 0.872 | 1.256 | 1.783 | +0.024 |
| Two obstacles .0009 | 0.720 | 2.079 | 2.267 | −0.065 |
| Half speed .0009 | 0.484 | undefined | undefined | +0.174 |
| Off .0009 | 1.414 | 1.746 | 1.915 | −0.082 |
| Off .009 | 1.104 | 1.359 | 1.684 | −0.090 |
| Pulses .0009 | 3.488 | 1.709 | 1.194 | −0.222 |
| Pulses .009 | 2.371 | 1.414 | 1.456 | −0.064 |

**Interpretation.** No compensated excess appears in the continuous weak grid row, despite the clear temporal storage imbalance. More obstacles increase the matching discrepancy and $R$ substantially. Half speed produces no measured clusters, so a cluster extrapolation is inapplicable. Late in the .009 grid run (50–80) $I_*/M=0.931$ despite strong export, whereas in weak damping it is 1.346. In the strong-damping late window $B_*/I_*=1.095$ and $I_*/M=1.071$. Thus even a modest shoulder can coexist with approximate matching. Using 20% agreement as an explicit descriptive tolerance, the two near-unity late matching ratios (0.931 and 1.071) pass, while none of the intervention rows pass the core-slope test. For the clearest excesses the dipole correction even has the opposite sign relative to the uncorrelated baseline. This excludes that simple additive explanation on its own. It does not exclude all effects of dipole formation, particularly suppression of the IR denominator.

Halving the step gives weak-grid gain 8.146 and $B_*/I_*=0.741$. Refining space as well gives 8.583 and 0.741, with $T_L=+0.237$. Varying $\epsilon$ from 0.03 to 0.10 gives gains 8.19 to 8.05 and $T_L$ from +1.06 to +0.13. The unregularized nominal gain is 8.20. The separate conversion and unresolved terms have greater resolution sensitivity than the gross imbalance. These finite tests select regimes and demonstrate failure of a universal injection explanation. They cannot assign numerical terms to the published larger-box trajectories without those fields, or locate a universal damping boundary.
