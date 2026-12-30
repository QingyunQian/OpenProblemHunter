# PC-9800 · Fluid-rest-frame spectra and signed work in a transient obstacle experiment

**Partial result.** This calculation concerns a transient with one initial noise realization. I withdraw the strong pulse-specific spectral explanation and any universal bottleneck or continuity criterion.

The new calculation transforms the field before forming the weighted velocity, differentiates that same observable and regenerates the spectra, budget and vortex diagnostics for all trials. The earlier laboratory-frame tables are superseded.

## Experiment

In units of the reference healing length, sound speed and background density, solve on a periodic square of side 64
$$
 \dot\psi=-(i+\gamma)H\psi,\quad
 H=-\nabla^2/2+V+|\psi|^2-1.
$$
Use a row at $x=32$ of one or two equally spaced obstacles. Each period contains a Gaussian of peak 10, $1/e^2$ radius $\sqrt8$, evaluated by nearest image. The geometric forcing estimate $k_f=\pi/\sqrt8$ is 1.11 as in [Reeves et al.](https://arxiv.org/abs/1209.5824). The numerical box, height and arrest interval differ. Initialize from 600 relaxing split steps of 0.04 without the flow, then add phase $2\pi m x/64$ with winding $m=8$ (speed 0.7854) or 4 and Gaussian phase noise of rms 0.002, seed 510. An obstacle fixed in this frame arrests the moving fluid. This is a transient grid experiment.

Use complex Fourier collocation, $128^2$ and time step 0.04, with $160^2$ and 0.02 checks. The kinetic propagator is diagonal. In each half potential step at fixed $a=V-1$ the density solves $\dot\rho=-2\gamma(a+\rho)\rho$. The solution has denominator $1+\rho(0)(1-e^{-2\gamma a t})/a$. Its log also gives the integrated nonlinear phase. In interventions remove the grid at time 50, either alone or with phase multiplications $\exp[-0.15 i\cos(22\pi y/64)]$ at times 50,55,...,75. Before intervention the states coincide.

## Frame correction

Write \(U=2\pi m/64,\ U_d=\exp(-iUx)\). Evolve the original lab equation above. In every diagnostic below use \(\psi=U_d\psi_{\rm lab}\), and transform **each** lab right-hand side by the same \(U_d\). In particular apply the kinetic multiplier before demodulating the derivative. Thus the background winding is removed from the weighted velocity without modifying the dynamics or replacing the lab damping by a different operator. A spatial translation of the resulting periodic fields does not change the continuum integrated spectra. This is the imposed initial rest reference, not an instantaneous mean-flow subtraction.

For stable differentiation near moving zeros set $d=\sqrt{|\psi|^2+\epsilon^2}$, $q=\Im(\bar\psi\nabla\psi)/d$, $v=q/d$, with $\epsilon=0.06$. The **spectra and continuity test** use the original $\epsilon=0$ density-weighted velocity. Compute the Fourier transverse projection $I$ and longitudinal complement $C$. Real-field derivative wavevectors have zero Nyquist component along each Nyquist axis. At zero derivative vector keep both components in $I$. Split $I$ into uniform $Z$, nonzero low $L$ below 0.8, band $B$ from 0.8 to below 1.4 and high $H'$ above it. The mask radii use the full physical wavenumbers. Write $b=I_B$ and $E_B=\langle b,b\rangle/2$, with the real spatial integral as inner product.

For a complex right-hand side $g$ its exact instantaneous work in this collocation model is
$$
 W(g)=\left\langle b,
 \frac{\Im(\bar g\nabla\psi+\bar\psi\nabla g)}{d}
      -q\frac{\Re(\bar\psi g)}{d^2}\right\rangle.
$$
This follows by differentiating the norm and using self-adjoint idempotent projection. Evaluate separately on the kinetic, potential, interaction and damping terms. Write the last three works as $V_B,P_B,G_B$. Potential work is direct forcing of the projected field, including the density depression around obstacles. It is not energy per counted vortex times the creation rate. The static potential need not inject total Hamiltonian energy.

Use skew advection $Aq=-[v\cdot\nabla q+\nabla\cdot(vq)]/2$, with divergence on the advecting index. This is the advective part for the square-root density weight where the hydrodynamic description is smooth, by the continuity equation. For each component $q_j$ define $T_j=\langle b,Aq_j\rangle=-\langle Ab,q_j\rangle$. Periodicity and the skew differentiation matrix make this pairwise antisymmetric **even on the grid**. Thus $T_B=0$ and positive $T_L$ means transfer **from** lower modes. Define $R=W(iU_d\nabla^2\psi_{\rm lab}/2)-\sum_j T_j$. The diagnostic is
$$
 \dot E_B=V_B+T_Z+T_L+T_{H'}+T_C+R+P_B+G_B.
$$
$T_C$ is exchange with the longitudinal velocity via advection. $R$ retains dispersive stress, core regularization and discrete product-rule errors. Assigning it all to sound would be unwarranted. $G_B$ need not be negative in a given projection. The continuum interaction term is longitudinal for this regularization. The implementation measures its small discrete leakage. Check the sum against endpoint changes using 0.2-spaced trapezoids and add the exact before/after energy jump at each pulse to $V_B$.



## Corrected observations

For the steady obstacle protocols use times 20–80, and for the interventions 50–80. Negative L indicates transfer to low nonzero modes. The work column includes the measured impulse jumps when pulses occur. The last two columns use the unregularized spectra and cluster normalization defined below.

|protocol|band change|direct work|L|B*/I*|I*/M|
|---|---|---|---|---|---|
|one obstacle 0.0009|8.651|7.474|−1.461|1.028|1.219|
|one obstacle 0.009|3.506|5.304|−8.774|0.993|0.901|
|one obstacle 0.03|5.438|4.417|−3.755|1.113|0.992|
|two obstacles 0.0009|12.875|12.979|−9.339|0.976|1.509|
|half winding 0.0009|1.993|1.335|0.504|0.922|undefined|
|refined weak grid|8.997|7.484|−2.289|1.027|1.098|
|remove 0.0009|1.463|0|−1.432|1.584|1.535|
|remove and pulse 0.0009|4.822|−0.020|1.789|1.613|1.585|
|remove and pulse 0.009|−0.702|0.157|−1.339|1.349|1.303|

At weak damping potential injection exceeds export to large nonuniform scales. Longitudinal exchange also contributes +4.115. At 0.009 the band grows even though that export exceeds direct work, so other terms are essential. The 0.03 grid has a modest spectral excess. Both weak removal protocols have a much larger excess. Their difference in ratios is just 0.029, with no ensemble error estimate. Pulses change the time increment appreciably without a correspondingly large change in spectral ratio. The weak pulsed budget includes a residual 6.518 and high-band transfer −7.782. Endpoint minus integrated work is +0.176 there and −0.102 without pulses. The [full diagnostics](rest.txt) print the defect for each case. The residual includes the reference change in the kinetic split and should not be identified with a unique physical mechanism.

For a descriptive 20% tolerance around unity in the continuity estimate, the moderate and stronger single grids and the refined weak run pass. The coarse weak grid misses narrowly. The two-obstacle and weak removal examples miss substantially. The half-winding case has zero measured cluster normalization. The empirical UV-normalized test is distinct, for instance 1.507 on the coarse weak grid. No convergence accuracy follows from this illustrative tolerance.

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

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009800/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14357#issuecomment-8212573441) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/72e67a54f1c871b244623b0a9b1df81f42271a9c/problems/fluid-dynamics/PC-009800-grid-work-and-transfer) · [Sources and checks](README.md)
