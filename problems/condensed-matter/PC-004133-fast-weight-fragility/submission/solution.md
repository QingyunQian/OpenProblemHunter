# From one soft coordinate per rearranging region to an area–fragility law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Scope and result

[PC-4133](https://openrsi.foundation/openrsi-physics/commons/p/PC-004133/) asks for a microscopic model linking a spectral area ratio to the slope of structural relaxation at fixed pressure. Let $R=W_f/W_b$ denote the area of the fast quasielastic component divided by the area of the excess boson band, both at $T_g$. It corresponds to $\delta^2(T_g)$ in [1,2]. I use the two-component decomposition of [2, Fig. 20(b)]. Panel (a) compares heights and is excluded.

The approximate proportionality in the measurements is already known [1]. Here a specific activated model derives

$$
 m=C R,\qquad C=\frac{h}{K a^2\ln 10}
$$

from a count of modes and an enthalpy of activation. A shared coefficient of about 490 gives a leave-one-out mean absolute error of about 7 fragility units on the six points of [2], with errors up to about 16. The coefficient is calibrated. The model predicts the shape, the zero intercept, a microscopic meaning for the scale, and how the relation should fail. The numbers are a quantitative account of the reported trend. There is clear residual scatter.

## Model at fixed pressure

Take statistically equivalent rearranging regions, each with $n$ local units. All quantities below are for one region. Use a classical, equal-time, displacement-weighted spectrum after removal of the smooth acoustic background and the structural central line. Assume uncorrelated scattering weights, or an average over random signs of equal probe coupling. This gives a trace of local spectra. A substantial frequency-dependent contrast specific to a material would require a separate calibration.

1. Each unit has a symmetric fast double well with displacements $\pm a$ along its active coordinate. Let the two switching rates be $\gamma/2$. The two-state generator gives correlation $a^2\exp(-\gamma |t|)$. Take $\gamma^{-1}$ of order a picosecond. Rates may vary among sites.
2. A collective low-stiffness vibration of the region supplies one excess normal coordinate $Q$ with energy $KQ^2/2$. Its projections $e_i Q$ on the units have $\sum_i e_i^2=1$. Other vibrations belong to the reference background or lie outside this band. The coordinate is a damped harmonic oscillator at thermal equilibrium, with $K=M\Omega^2$. Distinct inertias at the same $K$ can broaden the band without changing its area.
3. A slow structural renewal changes a configuration label. Give a region activation enthalpy $nh$ and activation entropy $n k_B s$ and a transition-state attempt time $\tau_0$. One realization is an equal displacement $d$ on every unit along $e_i=1/\sqrt n$. The saddle at $Q=\sqrt n\,d$ costs $Knd^2/2$, so $h=Kd^2/2$ if the harmonic cost is continued to the dividing surface. A factor $\exp(ns)$ in the transition-state weight follows from $n$ transverse classical modes whose well-to-saddle frequency ratio is $\exp(s)$ per mode, by their Gaussian partition integrals. These transverse coordinates can be outside the measured band. The harmonic continuation is optional. The rate law only needs the activation enthalpy.

A precise kinetic implementation refreshes the label at rate
$\tau_0^{-1}\exp[n(s-h/(k_BT))]$ by drawing a new independent label from its equilibrium distribution. This generator is reversible. Any centered observable of the label loses its correlation after the first refresh. Its normalized correlation is exactly $\exp(-t/\tau_\alpha)$. The fast subsystem can evolve independently between renewals. The construction uses coarse-grained transition-state kinetics, without assigning each picosecond flip an irreversible structural displacement.

## Integrated spectrum

Use one-sided densities normalized to equal-time variance. The unit-area shapes for the fast and vibrational modes are respectively

$$
 L_\gamma(\omega)=\frac{2\gamma}{\pi(\gamma^2+\omega^2)},\qquad
 D_{\Omega,\eta}(\omega)=\frac{2\eta\Omega^2}{\pi[(\Omega^2-\omega^2)^2+\eta^2\omega^2]} .
$$

The first follows by cosine transform. For the second use
$\ddot Q+\eta\dot Q+\Omega^2 Q=\sqrt{2\eta k_BT/M}\,\xi(t)$
with unit white noise. Its stationary variance is $k_BT/K$ by equipartition. Integration over positive frequencies therefore gives

$$
 W_f=na^2,\qquad W_b=\frac{k_BT}{K}\sum_i e_i^2=\frac{k_BT}{K},\qquad
 R=\frac{n K a^2}{k_BT_g}.
$$

The normalization of the collective eigenvector is essential. Its integrated weight per **unit** decreases as $1/n$. The fast weight per unit remains constant. This is consistent in direction with the possibility in [1] that much of the correlation comes from the boson band. A Debye-normalized peak height is a different observable and is not equated to this area.

## Structural response

At fixed pressure take the parameters constant to first order near $T_g$. With $x=T_g/T$,

$$
 \log_{10}\tau_\alpha=\log_{10}\tau_0+
 \frac{n}{\ln 10}\left(\frac{hx}{k_BT_g}-s\right),
 \qquad m=\frac{nh}{k_BT_g\ln 10}.
$$

Eliminating $n/T_g$ yields the stated relation. In the saddle example $C=(d/a)^2/(2\ln 10)$. With distinct probe couplings the inferred displacements are probe weighted. The fitted effective $d/a$ is about 48 in the equal-coupling example. An independent test would compare the barrier per participating unit with the measured harmonic cost of a fast displacement. The data constrain their ratio, not $n$ separately.

There is a subtlety in varying the regions between liquids. A common $\tau_0$ and a common defining time $\tau_g$ impose

$$
 m=\log_{10}(\tau_g/\tau_0)+ns/\ln 10.
$$

For $s=0$ the common attempt time would give just one fragility. Nonzero activation entropy lets the same microscopic ratios yield a range of fragilities. For example $\tau_0=10^{-12}$ s, $\tau_g=100$ s and $s=2.5$ give $m$ about 27, 36, 57 and 79 at $n=12,20,40,60$ after solving for $T_g$. These are illustrative model values.

The derivation is local in temperature. It does not require Arrhenius dynamics over the whole liquid range. In a transition-state description with activation free energy $\Delta G(T)$, differentiating $\Delta G/T$ gives $m=\Delta H(T_g)/(k_BT_g\ln 10)$ for constant attempt time. As an explicit curved extension, add one independent two-level spectator of energies $0,E$ per unit in the basin, with only the lower state accessible at the saddle. The extra term in $\ln\tau_\alpha$ is $n\ln(1+e^{-E/(k_BT)})$, strictly convex in inverse temperature. The law uses the effective enthalpy per unit $h-E/(1+e^{E/(k_BT_g)})$ in that case. Its ratio to $K a^2$ must be common for the same collapse.

## Numerical comparison and limitations

I digitized the six markers in [2, Fig. 20(b)] by color and centroid and checked axis positions visually. The scale is marked every 0.05 in area ratio and 20 in fragility. I rounded to 0.01 and one unit, respectively. These are readings of a published graph. They do not carry the precision of raw spectroscopy. The test uses all markers regardless of material identity.

For each held-out point fit only $C$ on the other five by minimizing the vertical squared errors, giving $\sum R_i m_i/\sum R_i^2$. This tests shared calibration within the published set. It is not an independent replication of the empirical trend.

|Area ratio|Read $m$|Prediction omitting that point, approximately|
|---:|---:|---:|
|0.05|22|25|
|0.08|44|39|
|0.10|50|49|
|0.13|60|65|
|0.14|81|65|
|0.20|90|104|

The rounded full-sample slope is $467600/954$. Mean absolute prediction error is about 7, versus about 23 for the mean of the other five. The two largest ratios have opposite-signed errors of approximately −16 and +14. This is substantial for a six-point set. Perturbing each input by up to 0.002 horizontally and 1 vertically gives the conservative scale envelope defined in the [calculation](../analysis_fig.py) by minimizing each numerator term and maximizing each denominator term, and conversely. It addresses coordinate sensitivity alone. There are no experimental error estimates in this regression. The residuals and small sample do not justify a precise universal proportionality constant.

The assumption that needs testing most directly is the count of excess modes. For $b$ equally soft modes per region and a fast fraction $f$, the derivation instead gives $m/R=bh/(f K a^2\ln10)$. Extensive $b$ can destroy the proposed link. Likewise quantum occupation corrections, coherent optical form factors, broad distributions of rearranging sizes and a varying microscopic prefactor may change the slope. A direct falsification would measure these mode counts and local displacement variances independently and check the predicted scale across liquids with matched scattering conventions.

## References

1. Novikov, Ding and Sokolov, [Phys. Rev. E 71, 061501 (2005)](https://doi.org/10.1103/PhysRevE.71.061501), Figs. 12–13 and Eqs. (17)–(18), for the known proportionality and Debye normalization.
2. Novikov and Sokolov, [Entropy 24, 1101 (2022)](https://www.mdpi.com/1099-4300/24/8/1101), [open article PDF](https://mdpi-res.com/d_attachment/entropy/entropy-24-01101/article_deploy/entropy-24-01101.pdf), Fig. 20(b), p. 27 and surrounding discussion for the integrated-weight data and the distinction from a height ratio.
3. [Dynamics of strong and fragile glass formers](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.71.2062), for the early spectral comparison.
