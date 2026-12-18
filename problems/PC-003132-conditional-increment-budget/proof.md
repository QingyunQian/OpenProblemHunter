# A conditional restoring-rate test for inverse cascades

Normal scaling need not be a property of an entire inverse cascade. Here is a sufficient dynamical condition and a finite-scale identity separating forcing inhomogeneity from the conditional transport of rare increments. The test uses the terms of the equations of motion. It does not assume that two-dimensional turbulence always satisfies a similarity ansatz.

## Inputs

Take stationary fully resolved dynamics, for example a Galerkin approximation, with additive Gaussian white-in-time forcing concentrated at small length. Use uniform sampling of position and direction or a specified homogeneous direction. For $Z=\delta_r u_L$ the instantaneous deterministic drift $F$ is the longitudinal difference of
$$-u\cdot\nabla u-\nabla p+\nu\Delta u-\mathcal D u.$$
For $Z=\delta_r a$ it is the difference of
$$-u\cdot\nabla a+\eta\Delta a-\mathcal D_a a.$$
The velocity in the second case evolves with magnetic tension. Pressure projection is absent from the scalar equation, but treating $a$ as independent of the advecting field would be wrong. Use Itô forcing variance $2D$ per time for the increment. For homogeneous isotropic forcing $D$ is the covariance difference between zero and $r$ in the given component. Allow $D$ to depend on sampled position or orientation. Require finite moments, positive mean injection and stationary boundary terms vanishing at infinity. No Markov closure of the increment itself is necessary.

Write $\sigma_r^2=\langle Z^2\rangle$, $Y=Z/\sigma_r$, $d_r(y)=\mathbb E[D\mid Y=y]/\langle D\rangle$ and
$$b_r(y)={\sigma_r\over\langle D\rangle}\mathbb E[F\mid Y=y].$$
Testing with smooth functions in the stationarity identity gives
$$(d_r p_r)'=b_r p_r$$
for the normalized density, since an integrable stationary law on the line has zero probability current at infinity. Thus on a connected support with $d_r>0$ the normalized shape is proportional to $d_r^{-1}\exp(\int^y b_r/d_r)$. Each drift contribution can be binned separately in a simulation. The time scale removed here is $\sigma_r^2/\langle D\rangle$. Neither drift nor forcing can be dropped just because the mean flux is constant.

## Conditions

* Exact collapse of both conditional functions in these units forces shape collapse, hence $\zeta_p=hp$ wherever moments exist if $\sigma_r\propto r^h$. Constancy of $(b_r-d_r')/d_r$ is sufficient as well. This requires a common support and no atoms.
* For **exponents alone**, it suffices that $0\le d_r\le d_*$ and $-yb_r(y)\ge c y^2-C$ uniformly across the range and as it expands, $c>0$. Indeed stationarity tested with $Y^{2m}$ gives
$$c M_{2m}\le [C+(2m-1)d_*]M_{2m-2},\quad M_p=\langle |Y|^p\rangle.$$
Thus all fixed moments are uniformly bounded above. For $p\ge2$ the lower bound is one, and for smaller positive orders apply Paley–Zygmund to $Y^2$ using the fourth moment. This yields linear limiting log exponents, allowing bounded finite-range changes of shape. For exact power laws with fixed prefactors use the first condition.
* Define observable-dependent restoring coefficients
$$k_{2m}=-{\langle Y^{2m-1}b_r(Y)\rangle\over M_{2m}},\qquad
d_{2m-2}={\langle Y^{2m-2}d_r(Y)\rangle\over M_{2m-2}}.$$
Then $k_2=d_0=1$ and the sixth-order hyperflatness is exactly
$$H_6=M_6=15\,{d_2d_4\over k_4 k_6}.$$
Consequently $\zeta_6-3\zeta_2$ equals the log slope of this ratio when powers exist. The coefficients are computable directly as drift and injection projections. A change of $H_6$ cannot fix each factor separately. In homogeneous forcing $d_2=d_4=1$, so changing hyperflatness diagnoses a change in the product of the two normalized restoring rates. For a rise from 15 to 20 the required change is from one to $3/4$. With spatially sparse forcing preferential injection into high-amplitude events can instead change the numerator. For deterministic or temporally correlated forcing one cannot substitute a white injection rate. Include forcing in the drift or augment the dynamical state.

## How the two observables can differ

With broad space filling excitation, approximately scale-similar advective and pressure contributions in longitudinal velocity units suffice for nearly normal longitudinal increments. Under the usual isotropic inverse energy third-order law and nonvanishing scale-independent signed skewness this gives $h=1/3$. The corresponding potential flux is a **mixed** velocity and squared-potential-increment moment. It cannot fix a pure sixth potential moment. In particular a common $h$ for both observables is unnecessary. Transverse velocity also has a different pressure projection. A rare jump of $a$ across a magnetic sheet samples the integral of $B$ along the separation. Both its crossing probability and the potential contrast of magnetic domains can change with scale. In such a population the dimensionless restoring rate of large events can be smaller than that of ordinary fluctuations, even for homogeneous random forcing.

For an explicit soluble conditional mechanism let a fraction $p(r)$ sample a weakly restored population. In injection units the two stationary zero-mean Gaussian components have variances $1$ and $R>1$ (e.g. independent Ornstein–Uhlenbeck environments with damping rates $1,1/R$ and common diffusion). Then
$$H_6=15{1-p+pR^3\over(1-p+pR)^3}.$$
This is 15 at both endpoints and has an interior peak. The effective drift is the posterior-weighted sum of the two restoring drifts. With $R=2$, $p=1/5$ gives $H_6=20.83\ldots$. A scale-dependent fraction can therefore produce a modest hump as in the magnetic-potential measurements in Fig. 12 of [Banerjee and Pandit](https://arxiv.org/pdf/1403.6607), while a fixed mixture produces scale-independent non-Gaussian statistics. A bounded variance ratio by itself does **not** prove anomalous exponents. In a growing scale range, let instead $p=\ell^\beta$, $R=\ell^{-\gamma}$ for $\ell=r/L\ll1$ with $\gamma<\beta<3\gamma$. The second moment stays of order one but $H_6\sim15\ell^{\beta-3\gamma}$, a genuine slope defect. The uniform restoring bound then fails in the tails.

This last model is a mechanism, not a fit or a derivation of sheet populations from the MHD equations. Measure the conditional drift budget and repeat with and without separation segments crossing strong magnetic gradients, retaining population weights. It can falsify the sheet explanation. The result identifies sufficient dynamics for normality and a discriminating equation-level diagnostic of failure, without inferring universality from finite hyperflatness data. The check integrates the two-component conditional drift directly.
