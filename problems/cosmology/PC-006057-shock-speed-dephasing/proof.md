# PC-6057 · Conditional shock dephasing and sensitivity to side correlation

**Partial result.** The side covariance and weighted speed distribution are missing. The model does not establish the cause of the measured damping or predict both the carrier and width independently.

The source already reports a simple width estimate. The additional result is the dependence on the two-sided velocity law and a direct comparison of its sensitivity with the fit spread.

## Mechanism and observable

Set light speed to one and write $c=1/\sqrt3$ for the sound speed. The bag equation of state in arXiv:2505.17824v1 (S) fixes this speed in both phases. A fluctuating material sound speed cannot explain this run. The mechanism tested here is **ballistic phase mixing of steepened compression fronts**. Nonlinear steepening transfers longitudinal power to shocks, collisions give different fluid velocities on their two sides, and those velocities determine how fast each front moves. A coherent vortical component can carry both sides together. The oscillation measures a mean front speed, whereas the decay measures the dispersion around that mean.

These are conditional model calculations. It gives a way to falsify the proposed process using one-time flow measurements. The reported decorrelation fits alone do not uniquely identify the process.

## From fronts to the normalized correlation

Let $s=k\Delta t$. With the normalization of S Eq. 19, a common amplitude decay cancels. To see which motions remain, take the Fourier transform of the divergence of a piecewise smooth velocity field. Each jump surface contributes
\[
 ik v_\parallel(\mathbf k)\ \supset\
 \int_{\mathcal S} J(\mathbf x)\exp[-i\mathbf k\cdot\mathbf x]\,dA,
 \qquad J=[\mathbf v\cdot\mathbf n].
\]
This follows by integration by parts on both sides of the surface. At wavelength short compared with curvature radii and long compared with front thickness, smooth nonstationary patches cancel. The surviving stationary points have $\mathbf n=\pm\hat{\mathbf k}$. Equivalently, a large locally planar patch has a tangent-plane Fourier transform sharply peaked at zero tangential wavenumber. To leading order, displacement normal to the front therefore changes phase by $\pm sV$.

For decorrelated positions of distinct patches the cross terms vanish on ensemble or shell averaging. Within the same patch assume persistent normal, amplitude up to common decay, and approximately constant velocity on the lag. The normalized correlation then becomes
\[
 D_\parallel(k,\Delta t)=\operatorname{Re}\left\langle e^{isV}\right\rangle_W,\qquad
 W\propto J^2\,dA.
\]
For a smooth curved surface the stationary-point amplitude squared contains inverse absolute Gaussian curvature, which cancels the Jacobian from averaging over directions in the Gauss map. This gives the stated area weighting for isotropic unresolved shocks. At finite thickness include the squared normal form factor. Unequal patch survival or changing jumps require the two-time product of amplitudes divided by their rms norms. The assumptions above are precisely what reduce it to a one-time speed distribution.

For weighted mean $m$ and variance $V_\parallel^2$, the complex correlator has log $ism-s^2 V_\parallel^2/2-i s^3\kappa_3/6+\cdots$. A Gaussian speed distribution gives the damped cosine exactly. At small lag any finite second moment gives the same quadratic envelope curvature. Random constant speeds over the lag give the $k^2\Delta t^2$ scaling. Rapidly renewed speeds would give a different late-time law, since the displacement variance is $2\int_0^{\Delta t}(\Delta t-u)C_V(u)\,du$ for stationary speed fluctuations with covariance $C_V$.

## The factor setting the width

Consider a normal shock in one phase, outside the scalar wall. Write $u,d$ for upstream and downstream lab velocities along the propagation normal. Neglect tangential velocities in the jump law. In the shock frame the positive inflow and outflow magnitudes are $a=(V-u)/(1-Vu)$ and $b=(V-d)/(1-Vd)$. The energy and momentum fluxes are common, $F=w_i\gamma_i^2 a_i$ and $P=F a_i+p_i$, where $w_i=e_i+p_i$. Also $e_i=F/a_i-P$. Subtracting the two sides gives
\[
 ab=(p_d-p_u)/(e_d-e_u)=c^2,\qquad
 (V-u)(V-d)=c^2(1-Vu)(1-Vd).
\]
This is the same-phase bag jump law. Use the larger root for right-moving compressions $d>u$. For example $u=0,d>0$ gives $V>c$, even though the linear wave speed is fixed. Differentiating at $u=d=0,V=c$ gives
\[
 V=c+(1-c^2)\frac{u+d}{2}+O(u^2+d^2).
\]
Thus the common boost carries a relativistic coefficient $1-c^2$ and independent side fluctuations enter with half weight apiece. The jump itself sets the brightness of a front in the velocity power spectrum, while the side **sum** sets its first-order speed.

Here is a concrete closure. Let $u=X+Z$ and $d=D_0+Y+Z$. Independent centered Gaussian normal components $X,Y$ with variance $L^2$ represent different colliding compressive flows. A larger-scale vortical contribution $Z$ with variance $T^2$ is common and independent. The Gaussian assumption models a sum of many shell contributions at the two faces. This independence is testable and need not hold for adjacent shocks in a single coherent train. $X+Y$ is independent of $Y-X$, so selecting $d-u>0$ and weighting by $(d-u)^2$ leaves the speed fluctuation Gaussian to this order. In particular
\[
 \boxed{V_\parallel=(1-c^2)\sqrt{L^2/2+T^2}},\qquad
 D_\parallel\simeq\cos(ms)\exp[-V_\parallel^2s^2/2].
\]
For equal side variances and correlation $\rho$ replace $L^2/2$ by $L^2(1+\rho)/2$. More generally use the directly weighted variance of the larger jump-law root. This last prescription needs no Gaussian independence and predicts the full characteristic function including phase corrections.

## Test against S

Use the one-component rms **three-velocities** $L=.140,T=.028$ in S Table 7 as proxies for the side and common fluctuations. They are averages of reference and end measurements, not local conditional statistics. S reports strong compressional dominance, enthalpy-velocity correlation and visible shocks, which motivate testing this identification. The width calculation uses no measured decorrelation parameter. It gives 0.068586, with 92.6% of the variance from the two-sided compression term.

| $kR_*$ | fitted width | fitted $m/c$ | side correlation implied by the linear law | predicted $1/e$ lag in $R_*$ |
|---:|---:|---:|---:|---:|
|40.96|.063|1.130|−.169|.503|
|51.61|.067|1.130|−.049|.400|
|65.02|.070|1.139|+.045|.317|
|81.92|.071|1.144|+.077|.252|

The rms width error over the four bins is .00322. Taking just $T$, just $L$ or the full unmodified one-component rms gives .03987, .07232 or .07509 respectively. This is a descriptive test against rounded fits from one realization, with no independent-error assumption. Inverting the formula for $\rho$ illustrates how little side correlation is required. It was not used to tune the prediction.

### Sensitivity and a competing estimate

Varying the unmeasured side correlation from $-0.2$ to $0.5$ changes the predicted width from 0.0619 to 0.0830 (approximately). For equally dispersed jointly Gaussian faces the sum and difference remain independent at those correlations, hence the same jump reweighting argument applies. The uncertainty from this choice exceeds the spread among the four fitted widths. The source observation $v_\parallel/(2\sqrt3)\simeq .070$ gives RMS discrepancy about .00384, close to .00322. These four points do not distinguish the mechanisms. In particular a calibrated carrier is not a prediction of $M_\parallel$ and the area-times-jump-squared side distribution and covariance have not been measured.

### Nonlinear and shape checks

To check the neglected velocity terms, integrate the **exact** jump law over the same side distribution, accepting $d>u$ and $|d|,|u|<1$ and reweighting by $(d-u)^2$. The verifier uses Gauss–Hermite quadrature in independent sum, difference and common coordinates. A zero directional drift already gives $m/c=1.031$ after shock selection, too low for this detonation. Calibrate the single normal drift $D_0$ to the measured average **oscillation** $m/c=1.136$. No damping data enter. This requires $D_0=.1565$ and predicts width .06682, skewness −.240 and excess kurtosis .214. Orders 24, 36 and 48 give widths agreeing within .00001. The drift is a conditional mean, distinct from the zero vector mean in an isotropic box. Measuring that mean in oriented compressions is a separate test.

Over $0\le sV_\parallel\le2$ the sampled maximum absolute difference of the nonlinear real correlator from a same-moment damped cosine is .047. Near one width it is .017 or less. A Gaussian approximation therefore describes the main envelope with a small phase asymmetry already at finite amplitude. Comparing against S's four **fitted curves**, keeping each measured carrier fixed to isolate decay and using the common leading width, gives maximum sampled correlation errors .061, .017, .015 and .025 over $0\le .068586s\le2$. For the centered nonlinear speed distribution the corresponding errors are .053, .047, .062 and .070. The check uses the analytic fits, not unreported simulation snapshots. The finite grid maxima are numerical diagnostics.

As a control, the same leading rule without retuning at $L=.080,T=.050$ in the deflagration gives .05033 against mean .053. Here $T$ alone performs nearly as well and the second bin would require $\rho\simeq.84$. The control does not discriminate between these mechanisms. No universality across transition types is assumed.

## Domain and discriminating measurements

The empirical scale range here is precisely the four bins above, for $\alpha_n=.67,\ v_w=.92$ and the S reference epoch $t_{\rm ref}T_c=1000$ near 95% conversion. With $R_* T_c=1024$ and spacing $1/T_c$ they have $k\Delta x=.04$ to .08. The first $1/e$ drop occurs at $s=\sqrt2/.068586\simeq20.6$, roughly 2.15 cycles for the measured carrier. The comparison through $s\simeq29.2$ covers lags up to .71, .57, .45 and .36 $R_*$ respectively. These are shorter than the global shock time $2920/T_c$ and eddy time $27535/T_c$ and are within the recorded evolution. The reported spectral cadence $40/T_c$ gives about three samples per oscillation at the high end. Do not infer precision late-time phase behavior from those data.

In addition one needs $kR_{\rm curvature}\gg1$, $k\ell_{\rm thickness}\ll1$, and little change of the weighted population before dephasing. More quantitatively, a speed drift bounded by $A$ per unit time gives phase error at most $k A\Delta t^2/2$ by integration. This must be small, and the normalized weights of surviving patches must remain close. The global times alone cannot guarantee those local conditions. Patch merger, coherent reflections, finite wall contributions and sweeping decorrelation beyond the ballistic window all delimit the explanation. A Gaussian cannot be exact at all lags for bounded relativistic speeds.

A decisive simulation check is to remove scalar walls, locate compressive fronts with simultaneous pressure and velocity jumps, orient their normals, and histogram their speeds with area times normal jump squared. Compare both its characteristic function and the side-sum covariance to the Fourier correlation. Subtract the predicted patch displacements before correlating. In this model the early Gaussian loss is removed to first order, whereas removing only vortical advection leaves most of it. Conversely a different ensemble of waves with exactly the same distribution of Doppler-shifted phase speeds would produce the same measured normalized correlator. This degeneracy leaves the proposed mechanism unverified.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006057/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13957#issuecomment-8207973534) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/59772e2f5f983df494531b46e8041211a9960fc6/problems/cosmology/PC-006057-shock-speed-dephasing) · [Sources and checks](README.md)
