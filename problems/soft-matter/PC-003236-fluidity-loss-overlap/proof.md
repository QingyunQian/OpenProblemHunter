# When random-barrier fluidity and a half-power loss flank overlap

## The common-window question depends on the response

There is an exact same-temperature connection for mechanical **compliance loss**. For **modulus loss** there is an additional, directly measurable factor. For **inherent single-particle motion** there is no general identification of the relaxation weights with shear weights, even in the same barrier landscape. Under a common RBM shape hypothesis the inverse-square-root flank can be a crossover but does not extend indefinitely. I quantify these statements with same-isotherm shear data, the RBM equations and a criterion for the microscopic identification.

## 1. An identity with no horizontal shifts

Use $G^*=G'+iG''$, $J^*=1/G^*=J'-iJ''$, and real dissipative fluidity $F'=\Re(1/\eta^*)$. For a liquid at angular frequency $\omega$,
\[
 F'=\omega J''=\frac{\omega G''}{G'^2+G''^2}.
\]
For any common log-frequency window, with $m$ denoting a local log slope or a common-weight log regression,
\[
 m[J'']=m[F']-1,\qquad
 m[G'']=m[F']-1+2m[|G^*|].
\]
Hence a common $-1/2$ compliance flank requires the fluidity to have slope $+1/2$. In contrast the modulus requires $m[F']+2m[|G^*|]=1/2$. The distinction can persist even when $G'$ looks flat on a linear plot. Neither formula identifies dielectric, optical, or calorimetric loss with shear. Those measurements project on different observables.

## 2. What the RBM prediction itself allows

Write $D$ for normalized complex mobility in the extreme-disorder prediction, $X>0$ for dimensionless frequency, $y=\log D$, and $z=iX/D$. The two analytic approximations quoted near Eq. (6) of Schrøder, Dyre and Scalliet are
\[
 y=z^{2/3},\qquad y=z(1+8z/3)^{-1/3}.
\]
The second corrects the low-frequency crossover. Use the branch from $D(0)=1$ and conjugate consistently under a reversal of Fourier convention. Their frequency scales differ by a constant. The first has the explicit solution $y=\tfrac32 W_0(\tfrac23(iX)^{2/3})$. The verifier uses this to initialize the second and tests its implicit residual. If $F'$ follows $A\Re D$, only an amplitude and a horizontal scale are free.

| allowed local slope error around $-1/2$ for $J''$ | first approximation, decades | second approximation, decades |
|---|---:|---:|
| 0.05 | 0.727 | 0.736 |
| 0.10 | 1.488 | 1.505 |

These are numerical spans of the **pointwise derivative** condition on a log grid (spacing 0.005 in natural log). They are different from fits to a finite flank. The reason the overlap is bounded can be seen analytically. At large frequency each equation gives
\[
 y+\tfrac32\log y=\log(CiX)+o(1),
 \quad C=1\ \text{or}\ \sqrt{3/8},
\]
respectively. In the second equation the correction from replacing $1+8z/3$ by $8z/3$ is $O(1/z)$ in the logarithmic relation. Thus $\Re y\sim\log X$ and $\Im y\to\pi/2$. In $D\simeq CiX/y^{3/2}$ the first real part arises from the small argument of $y$, giving
\[
 \Re D\sim \frac{3\pi C}{4}\frac{X}{(\log X)^{5/2}}.
\]
The $O(1/z)$ correction is smaller than $1/\log X$. Compliance loss then falls logarithmically. In the second formula its log slope at $X=10^2,10^4,10^6$ is about $-0.478,-0.295,-0.204$. This is an asymptotic statement about the analytic approximations. A finite-rate hopping model instead has a short-time jump-rate limit giving bounded $F'$ for its hopping part and a $1/\omega$ compliance-loss tail. Neither is an exact indefinitely extended half power. At still higher physical frequencies inertia and vibrations can invalidate the hopping description altogether.

## 3. Matched experiments and widening the window

I extracted 551 pairs of measured $G',G''$ values from the black crosses in Fig. 5a,b of Hecksher et al., keeping the two coordinates of each point at their original frequency, with no time-temperature superposition. This is an eight-isotherm test in squalane, a liquid with a substantial secondary relaxation. I use the measured values directly in section 1. The [paired data](shear.csv) derive from the published plots. They are distinct from their smooth model curves.

For each temperature take the highest sampled $G''$ as the reference (at 168 K it is the first point, so the peak is left censored). Fit $\log F'$ with $\log A+\log\Re D(\omega t_*)$ by least squares over the measured points from this reference up to 100 times its frequency. Use the second RBM equation. Keep both scales fixed when extending to the last measured point near 25.5 kHz. To measure overlap, scan every contiguous interval of at least one decade on the high side. Require

1. absolute log residual of the fixed RBM fit at most $\epsilon$ at every point,
2. a loss log slope between $-0.55$ and $-0.45$ on the interval,
3. a fitted constant times $\omega^{-1/2}$ with absolute log residual at most $\epsilon$ everywhere. This is exactly a range of at most $2\epsilon$ in $\log(\mathrm{loss})+\tfrac12\log\omega$.

Natural logs are used, so 0.10 allows factors $e^{\pm0.10}$. The resulting maximum spans are in decades. Zero denotes no qualifying full decade. The end residual is $\ln(F'_{\rm data}/F'_{\rm RBM})$. It is a test of a fit extended without retuning.

| K | reference Hz | initial fit RMS | end residual | $J''$ span at 0.10 | $J''$ span at 0.05 | $G''$ span at 0.10 |
|---|---:|---:|---:|---:|---:|---:|
|168|0.0103|0.020|2.870|2.25|1.63|0|
|170|0.0316|0.015|2.261|1.95|1.44|0|
|172|0.233|0.014|1.766|1.82|1.11|0|
|174|1.335|0.030|1.260|1.49|1.06|0|
|176|7.661|0.049|0.806|1.49|0|0|
|178|26.68|0.053|0.460|1.57|0|0|
|180|87.32|0.052|0.259|1.46|0|0|
|182|252.26|0.045|0.114|1.38|0|0|

For example, at 170 K a roughly two-decade fit has log RMS 0.015, yet at the top of the roughly six-decade range the data exceed the prediction by a factor near 9.6. At 182 K the last frequency barely extends beyond the calibration range, so it offers little independent extrapolation. A fitted flank can last longer than the pointwise-slope band in section 2. The tolerance sensitivity precludes treating an apparent exponent as precise. The two scales were calibrated on the loss flank, so agreement there measures shape compatibility, not a prediction of either scale.

**Secondary-process control.** The raw data contain all processes. To test the primary assignment, remove the fitted secondary compliance $W=J_\beta/[1+(i\omega\tau_\beta)^{0.36}]$ from the measured $J^*$, then invert to obtain the primary modulus. Use the published Fig. 7 parameters, stop before the first post-reference point where this subtraction exceeds half the measured compliance loss, and repeat the fit within that range. At 168 K the inferred last-decade primary modulus and compliance slopes are $-0.496$ and $-0.538$, but the end fluidity log residual is now $-0.401$. At 170 K the corresponding numbers are $-0.468,-0.543,-0.383$. No isotherm passes the common **modulus** test for a full decade even with this correction. At 168 K the corrected compliance has a 1.52-decade overlap at 0.10. The subtraction is a sensitivity test because the source's underlying primary model already assumes a half-power tail. The raw same-isotherm comparison above uses no such assumption. Secondary strength can mask the primary flank and can even change the sign of the extrapolation error.

## 4. What a common microscopic dynamics would have to mean

For a stationary diffusive displacement the Laplace-domain diffusivity is $s^2\mathcal L[\mathrm{MSD}](s)/(2d)$, where $d$ is dimension and $\Re s>0$. A common-shape conjecture would identify the real part of this quantity for the inherent trajectory with the dissipative fluidity up to vertical and horizontal factors. A constant vibrational plateau added to the MSD contributes a term proportional to $s$, invisible to the real part at $s=i\omega$. A frequency-dependent vibrational contribution need not be invisible. There is a stronger obstruction even if the inherent trajectory can be measured exactly.

Consider an equilibrium continuous-time network of inherent states with rates $w_{ij}$ satisfying detailed balance with $\pi$ and generator $L$. Use an antisymmetric lifted increment $d_{ij}$ per transition, either one tagged particle component or plastic strain. Write $j_i=\sum_jw_{ij}d_{ij}$ and $b=\frac12\sum\pi_iw_{ij}d_{ij}^2$. The exact response of this additive coordinate is
\[
 D_d(s)=b-\langle j,(s-L)^{-1}j\rangle_\pi
       =b-\sum_{\lambda>0}\frac{a_\lambda}{s+\lambda},
 \quad a_\lambda=\|\mathcal P_\lambda j\|_\pi^2 ,
\]
where $\mathcal P_\lambda$ is the spectral projector of $-L$. To derive this, the equal-jump term in the MSD is $2bt$. At positive lag $u$, conditioning on the state just after a jump gives the signed incoming rate $-j$ by detailed balance, and the mean future current $e^{uL}j$. The other term in the MSD is therefore $-2\int_0^t(t-u)\langle j,e^{uL}j\rangle_\pi\,du$. Laplace transformation gives the formula. For strain a conjugate field perturbing rates by $1+\beta f d_{ij}/2$ to first order gives direct drift $\beta b f$ and a distribution source $-\beta f\pi_i j_i$. Linear response gives the same transfer function times $\beta$, up to volume conventions. An elastic compliance contributes a purely imaginary term on the frequency axis.

For a finite network, matching real responses on any open frequency interval up to the factors $A,t_*>0$ is equivalent to matching the constant $b$ and all the nonzero spectral weights after rescaling. Indeed $\Re D_d(i\omega)=b-\sum_\lambda a_\lambda\lambda/(\lambda^2+\omega^2)$ is rational in $\omega^2$. Equality to $A\Re D_{d'}(it_*\omega)$ forces $b=A b'$ and each weighted pole $\lambda'$ to map to $\lambda'/t_*$ with weight $A a'_{\lambda'}/t_*$. The converse follows by substitution. The rates determine available poles, while displacement and stress coupling determine weights. For a vector MSD sum the coordinate measures with the same averaging convention.

A check in the verifier uses a three-site ring with symmetric edge rates 0.12, 1 and 3 and lifted unit steps, times an independent two-state internal rearrangement with both rates 0.7. Give strain the ring increments plus signed unit internal steps. The self MSD is unchanged by the internal steps. The shear response acquires $0.35s/(s+1.4)$, changing the real spectrum without changing DC. This example illustrates the exact projection criterion. It is not a simulation of squalane. The argument also works by adjoining a shear-active two-state coordinate to a barrier network exhibiting an accurate RBM self fit.

Consequently even an exact inherent MSD fit would not supply an additional universal exponent for shear. The experimentally testable overlap and breakdown are given above for one liquid. A common origin for the shapes is possible when these spectral measures track one another. A horizontal rescaling alone does not establish it. The cited inherent-motion studies and this squalane shear experiment are different systems. I make no claim of measured inherent trajectories in squalane, or that the same windows apply to unrelated response channels.
