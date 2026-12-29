# What angular energy flow could close the PSP–Solar Orbiter radial budget?

## Quantitative answer

The joint PSP–Solar Orbiter study reports a $49\pm9$ percent rise between 14 and 203 solar radii in its two-species mean budget, with total energy per pair fitted by $r^{0.15\pm0.02}$. Figure 4 gives a fitted inner level near 0.70 keV. Put $u=\log(r/14R_\odot)$ with the denominator understood as $14R_\odot$, $U=\log(203/14)$ and
$$
 E_{\rm obs}(u)=E_0 e^{pu},\qquad
 E_0=700\ {\rm eV},\qquad p=\log(1.49)/U=0.149123.
$$
Thus the **required signed lateral contribution** for exact closure of a steady fixed sector with no other residual is about **343 eV per outward pair**. For a 10° half-width equatorial band this requires a mean inward energy flux density on its two sides of just **2.63%** of the radial value, sustained with the correct sign. There is a crucial qualification. The spacecraft comparison is a statistical radial profile. It does not measure the signed fluxes across matching angular boundaries. The **actual share is unidentified** by that comparison. I give an exact accounting family with every share from zero through the full 343 eV and a separate bound on one possible physical carrier.

## Correct balance for a per-particle observable

For an ideal gas and ideal MHD write $J=n\mathbf v$ and
$$
 \mathbf F=\left(\rho v^2/2+\gamma P/(\gamma-1)+\rho\Phi\right)\mathbf v
  +[B^2\mathbf v-(\mathbf B\cdot\mathbf v)\mathbf B]/\mu_0 .
$$
Use the time-averaged **products** when waves are present. A nonradial speed alone cannot yield either side energy flux or its divergence. For a fixed angular sector $S$ on the unit sphere define $\mathcal E=r^2\int_S F_r\,d\Omega$, $\mathcal M=r^2\int_S J_r\,d\Omega$, $E=\mathcal E/\mathcal M$. Along its boundary take $\boldsymbol\nu$ tangent to the sphere and outward. Steady local conservation of energy and particle number gives
$$
 \frac{dE}{du}
 =-\frac{r^2}{\mathcal M}\oint_{\partial S}
    (\mathbf F_\perp-E\mathbf J_\perp)\cdot\boldsymbol\nu\,d\ell .
$$
Here $d\ell$ is angular length. The second term subtracts the energy change that would result solely from changing the particle denominator. It matters even if inward and outward material streams have almost canceling number flows. If the angular support moves, add the boundary integral of $(F_r-EJ_r)$ times its outward angular speed per unit $u$, with factor $r^2/\mathcal M$. This follows by differentiating both integrals with moving limits. A common scalar expansion correction cancels from the ratio. A genuine moving tube boundary needs the geometric term. Temporal storage and omitted sources would enter independently.

For the full longitude band $|b|\le B_*$ at latitude $b$, area in solid angle is $4\pi\sin B_*$, boundary length $4\pi\cos B_*$. If $\bar F_r$ denotes the radial mean and $H$ the boundary-length average of **inward** $F_\perp-EJ_\perp$, the required ratio is
$$
 H/\bar F_r=p\tan B_*.
$$
This ratio uses both sides together. Equal inward contributions give that value on each side. Strong through-flow with a much smaller signed net can do the same. Longitude contributions cancel for the full band. For a finite patch include both meridional and azimuthal faces and replace $\tan B_*$ by area divided by perimeter.

| Half-width | Required ratio | Range from 40–58% rise |
|---|---:|---:|
| 5° | 0.01305 | 0.01101–0.01497 |
| 10° | 0.02629 | 0.02219–0.03016 |
| 20° | 0.05428 | 0.04580–0.06226 |
| 30° | 0.08610 | 0.07264–0.09876 |

The corresponding 10° flux angle is only 1.51°, but this is a ratio of **net excess energy fluxes**. Equating it with a bulk velocity angle assumes a carrier and an energy contrast. On a whole sphere the boundary is empty. A simultaneous full-sphere increase cannot be supplied by angular transport.

## A constructive identification test

Take $s=\sin b$ and averaged axisymmetric currents. The steady conservation law for either current is
$$
 \partial_u(r^2 F_r)+\partial_s(r^2\cos b\,F_b)=0 .
$$
Fix $h=0.10,\ G=4,\ N=\sinh(Gh)/(Gh)$ and a positive constant $J_0$. For any $f\in[0,1]$ set
$$
 r^2J_r=J_0,\qquad r^2\cos b\,J_b=\nu J_0,\qquad
 \nu=fp/G,\qquad
 \mathbf F=e\mathbf J,\qquad
 e=E_0 e^{fpu-Gs}/N .
$$
Both equations are satisfied identically on the sampled strip, since $\partial_u e+\nu\partial_s e=0$. No net number cross-flow is needed. These are local strip solutions. They can also be smoothly extended as conserved mean currents by tapering $\nu$ to zero before the poles and solving the two one-dimensional transport equations outside the sampled characteristics. They carry no attribution to a particular spacecraft track.

Suppose the sampled band is $[s_c-h,s_c+h]$ with $s_c=-(1-f)pu/G$. Its particle-weighted mean is exactly $E_{\rm obs}$ for every $f$. At fixed boundaries the lateral term is
$$
 \frac{\nu}{2h}[e(u,s_c-h)-e(u,s_c+h)]=fp E_{\rm obs}.
$$
Boundary drift supplies the remaining $(1-f)p E_{\rm obs}$. Thus the lateral integral is **exactly $343 f$ eV per pair**, with identical apparent radial energy and mass profiles. The examples require $|J_b/J_r|\le0.0375$, a center shift in $\sin b$ of at most 0.100 and a specific-energy contrast of 2.23 between faces. These are testable requirements. The construction uses the measured **budget moments** as constraints and solves their conservation equations. It is not a reconstruction of the full magnetic and velocity fields. The interval $[0,1]$ adopts the convention that both contributions are nonnegative. If they may cancel there is no corresponding unit upper bound.

The full-side endpoint also has a local dynamical illustration. In the hydrodynamic limit of ideal MHD set smooth equatorial data with positive radial speed $V=60\log(r/R_\odot)+121$ km/s, $v_b=0.035 V$, $\rho V r^2$ constant and gas pressure fixed by
$$
 \frac{\gamma}{\gamma-1}\frac{P}{\rho}
 =E_{\rm obs}/m_p-\frac{V^2+v_b^2}{2}+\frac{GM_\odot}{r},
$$
using consistent energy units. The right side is positive. Indeed in eV per proton, replacing $e^{pu}$ by $1+pu+(pu)^2/2$ and omitting the positive gravity correction gives a concave quadratic lower bound on enthalpy exceeding 15 eV at both ends. The transverse speed is nonzero and subsonic for $\gamma=5/3$ since $m_pv_b^2<3$ eV and $m_pc_s^2>10$ eV. The steady compressible Euler system is noncharacteristic normal to this slice, its normal velocity factors being $v_b$ and $v_b\pm c_s$. Analytic local existence follows by solving for the normal derivatives and applying the Cauchy–Kowalevski theorem. The angular energy divergence must supply the entire radial rise there by conservation. This local consistency example concerns the effective energy and mass moments. It does not replace the observed magnetic wind by a hydrodynamic fit.

## Could the mean magnetic field alone do it?

Consider a restricted test, with radial material velocity $V$, no side matter current, and equal number-flux normalization on both faces and in the radial mean. The radial Poynting energy per pair is $S_r=B_\perp^2/(\mu_0 n)$ and the normal side component has magnitude $|B_r B_\nu|/(\mu_0 n)$. Consequently
$$
 |S_\nu|\le\sqrt{S_r m_p V_{A,r}^2}.
$$
This is sharp for a meridional transverse field. A purely azimuthal field contributes nothing across the latitude boundaries. For a scale test take the mean-field Poynting level around 20 eV in Fig. 4 and bracket it by 10 and 40 eV. Use the inner radial speed 279 km/s and $V_{A,r}\simeq268(1+60u/279.34)e^{-2.15u/2}$ km/s. This is a near-Alfvénic reference specified at 14 solar radii, then propagated using the measured speed and density fits and conserved magnetic and mass fluxes, $V_{A,r}/V\propto\sqrt\rho$. It is an assumed side normalization. The spacecraft do not measure both faces at all radii.

At 20 eV the outer cap is 10.88 eV. Tracking the fitted local slope at the outer radius would therefore require $B_*\le4.00^\circ$. Integrating the cap over $du$ and comparing it to $343\tan B_*$ gives the weaker necessary condition $B_*\le20.06^\circ$ for the integrated rise alone. For 10 and 40 eV the outer limits become 2.83° and 5.65°. Hence a steady 10° band cannot sustain the entire fitted profile by this restricted magnetic channel at those levels. Matter transport with unequal specific energies, correlated fluctuations and other channels are distinct possibilities.

## What would settle the actual fraction

At each radial bin one needs a common angular selection, side values of the signed **energy and particle** currents including covariance terms, and the motion of the sampling boundary. Integrate the first balance equation with the measured mass denominator and compare with 343 eV. A global simulation can supply these currents but should be sampled through the same angular and temporal selection before comparison. Neither the fitted radial powers, scalar expansion correction, nor the observation of a nonradial bulk flow substitutes for those data. Under exact fixed-sector steady conservation the entire residual is required laterally. Without that identification of the sampled sector the reported radial profile alone gives no unique fraction.
