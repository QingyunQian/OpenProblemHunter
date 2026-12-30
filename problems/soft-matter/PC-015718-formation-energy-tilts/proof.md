# The parent-energy contrast behind a glass formation slope

**Partial result.** A finite two-population landscape gives the count slope Δ(1−p) plus a finite-size correction of order 1/M while a separate structural population changes the pinching scale. An exact variance mismatch measures deviations. The published cold-window decomposition is 4.71 − 1.43 = 3.28. The model takes Δ as input and does not predict the soft-sphere value near 3.3 from its microscopic interactions.

## What the fitted number measures

The energy obtained from the count in the question is a **parent-ensemble energy contrast**. It need not be the mechanical work of inserting a local defect into one minimum. A fixed contrast in means and a changing response to a force dipole are compatible. Constancy of the contrast requires a condition on fluctuations, which is substantially stronger than a quartic density of modes. I derive that condition and test the resulting distinction on published measurements.

### A direct way to predict the slope without fitting a temperature series

Put \(\beta=1/(k_BT_p)\) and let \(U(X)\) be the configurational energy *before* the quench. Sample \(X\) in the canonical parent ensemble at fixed density and composition. For a fixed protocol define two nonnegative observables on the parent configurations:

* \(B(X)\) measures the low-frequency spectral weight of the resulting inherent structure. For example, take five times its per-particle count of nonphononic modes below \(\delta\), divided by \(\delta^5\). Average over any randomness in the quench at fixed \(X\). Then \(A_g\simeq\langle B\rangle\) in the quartic regime.
* \(W(X)\) is the mean of the individual pinching frequencies in that inherent structure, again averaged over the conditional quench. For a dipole \(d\) and Hessian \(H\), the squared response frequency in mass-weighted coordinates is \(d^\top H^+d/[d^\top(H^+)^2d]\), by taking the Rayleigh quotient of the displacement \(H^+d\). Remove translations. Average the frequency itself as in the original study.

Use a fixed spectral estimator, units, sample weighting and window. The following identities are exact at that window for \(A=\langle B\rangle\), \(\omega=\langle W\rangle\), \(\mathcal N=A\omega^5\). Passage to a tail coefficient requires convergence of both the coefficient and the energy moments used below. The identities address the specified count proxy. If the shape of the mode distribution changes, an independently counted population need not be proportional to it.

Let \( \langle f\rangle_O=\langle fO\rangle/\langle O\rangle\) and \(\Delta_O=\langle U\rangle_O-\langle U\rangle\). Differentiating under the integral gives
\[
 \frac{d\ln\omega}{d\beta}=-\Delta_W,\qquad
 E_{\rm eff}=-\frac{d\ln \mathcal N}{d\beta}
 =\Delta_B+5\Delta_W
 =\operatorname{Cov}\left(U,\frac{B}{A}+5\frac{W}{\omega}\right).
\]
These are single-temperature estimators. In particular, a liquid in which lower-energy parent configurations quench to stiffer minima has \(\Delta_W<0\) and stiffens on cooling. Its softest tail is preferentially sampled at higher parent energies if \(\Delta_B>0\). The frequency correction subtracts the part of that bias due to moving the frequency scale. The remaining energy contrast sets the measured formation energy.

In a basin decomposition the first weighted mean is, for example, \(\sum_i P_i B_i \bar U_i/\sum_i P_i B_i\) with parent basin probabilities \(P_i\) and within-basin parent energies \(\bar U_i\). In the harmonic approximation with the same number of nonzero modes in every basin, \(\bar U_i=U_i^{\min}+f/(2\beta)\). This common thermal contribution cancels in each contrast. Basin weights still contain the vibrational volume factor \((\det' H_i)^{-1/2}\). The curvature probed by a local dipole and the energy offset of a basin are distinct even in that approximation. Outside it, thermal and anharmonic basin energies must also be included. Using only quenched energies without checking this approximation can change the inferred cost.

### Necessary and sufficient conditions for constancy

For a temperature-independent quench kernel,
\[
 \frac{dE_{\rm eff}}{d\beta}=
 -[\operatorname{Var}_B U-\operatorname{Var}U]
 -5[\operatorname{Var}_W U-\operatorname{Var}U].
\]
Thus the weighted variances must sum to six unweighted variances throughout the interval. This imposes no requirement that \(\Delta_W=0\). With a nonzero reference slope \(E_0\), the absolute variation of the slope is bounded by the integral of the absolute variance mismatch. The corresponding deviation of \(\ln\mathcal N\) from its tangent is bounded by half the supremum mismatch times the squared inverse-temperature distance. These bounds make an approximately constant fitted energy meaningful without requiring pointwise constancy.

An equivalent microscopic test illustrates why a universal constant is restrictive. Let \(\mu,\mu_B,\mu_W\) be densities of states as measures on **parent energy**, with weights \(1,B,W\), respectively. Six independent parent copies give
\[
 \mathcal N(\beta)=
 \frac{\mathcal L(\mu_B*\mu_W^{*5})(\beta)}
 {\mathcal L(\mu^{*6})(\beta)}.
\]
An exact law \(C\exp(-\beta E_0)\) on an open interval holds if and only if
\[
 \mu_B*\mu_W^{*5}=C\,\mathrm{Translate}_{E_0}(\mu^{*6}).
\]
Indeed translation multiplies the Laplace transform by that exponential. Conversely, tilt both sides by \(e^{-\beta_* U}\) at any interior point. The tilted measures are finite, their moment generating functions agree near zero, and uniqueness gives the identity. This argument requires finite transforms on the interval and positive mean weights. It is independent of spatial dimension.

A consequence is that, for energy measures bounded below, an exact constant must equal
\[
 E_0=(U_{\min,B}-U_{\min})+5(U_{\min,W}-U_{\min})
\]
where the minima are lower support edges. If ordinary stable low-energy basins still have a nonzero pinching response, the second edge difference vanishes. A positive exact slope then needs a genuine edge shift for the low-frequency tag, as well as the full distributional matching above. A fitted value over a finite range does not establish such a gap. The effective slope at finite temperature is given by the energy contrasts, not by the edge alone.

### A solvable landscape with two energy scales

Here is a specified effective model in which the cancellation follows from the parent Hamiltonian and the response rule. There are $M$ independent binary defect variables and $M$ independent binary environments, with totals $n,m$. The parent energy is $U=\Delta n+\epsilon m$ with both costs positive and unit degeneracy. Thus $n,m$ are independent binomials with probabilities $p=(1+e^{\beta\Delta})^{-1}$ and $q=(1+e^{\beta\epsilon})^{-1}$. A quench freezes these variables. In a basin take the force-dipole response scale to be $W=\omega_0 e^{-am/M}$ with $a>0$. This amounts to an elastic block with stiffness $W^2$ in the probed directions. Each occupied defect contributes one local oscillator with conditional frequency density $5u^4/W^5$ for $0<u<W$. Thus $B=5(n/M)W^{-5}$ after the conditional average. The elastic response and the cutoff share a scale by construction. No factor involving the parent temperature enters the quench rule.

Define $Z_b=1-q+q e^{ba/M}$ and $q_b=q e^{ba/M}/Z_b$. Direct binomial summation gives
$$
 \omega/\omega_0=Z_{-1}^M,\qquad
 {\cal N}/5=p(Z_5 Z_{-1}^5)^M.
$$
The term linear in $1/M$ cancels in $\log Z_5+5\log Z_{-1}$. Write $V(x)=x(1-x)$. Weighting by $n$ replaces one Bernoulli trial by a success. Weighting by an exponential of $m$ changes its probability to $q_b$. Consequently
$$
 E_{\rm eff}=\Delta(1-p)+\epsilon M(q_5+5q_{-1}-6q),
$$
$$
 {\rm Var}_B U+5{\rm Var}_W U-6{\rm Var}\,U
 =-\Delta^2 V(p)+\epsilon^2M[V(q_5)+5V(q_{-1})-6V(q)] .
$$
For fixed $a$ both $M$-weighted differences are $O(1/M)$ by Taylor expansion in the log odds, since the constant and linear terms cancel. Thus dilute defects and a large environment yield a nearly fixed slope set by the insertion energy while $\omega/\omega_0\to e^{-a q}$ can change appreciably. Breaking the common scaling of the two spectral probes would spoil this cancellation.

In dimensionless units $\Delta=3,\epsilon=1,a=2.5,M=65536$, the response rises from .51051 to .88820 as $\beta$ goes from 1 to 3, and the slope moves from 2.85785 to 2.99969. The verifier also sums the joint distribution directly at $M=32$ and differentiates the count and energy numerically. These parameters are illustrative. This construction does not derive an insertion energy or the shared elastic scaling for a polydisperse particle Hamiltonian. It leaves that explanation, including the measured ratio to the onset temperature, open.

This also explains a physical route to coexistence. In the dilute regime, if a soft environment adds an approximately fixed energy and a weakly varying entropic multiplicity to its surrounding parent configurations, the count-weighted energy distribution is approximately shifted. The surrounding distribution can itself move substantially under cooling. Typical surviving cores can become smaller and stiffer as the elastic environment changes, as in the measured relation \(\omega_g\sim c_s/\xi_g\). In the measured proxy, a displacement of the frequency scale at fixed count changes \(A_g\) by the inverse fifth power, exactly opposing the frequency term. The residual energy contrast, rather than the full change in the quartic coefficient, is sensitive to changes in abundance. A microscopic shift is sufficient, but cannot be uniquely inferred from a finite near-linear plot.

### Numerical separation in the original data

I digitized Rainone et al., Figs. 4 and 5, pairing the inverse-temperature count markers with the dipole frequencies at the matching parent temperatures. Fit by least squares on the six cold points \(T_{\rm onset}/T_p\simeq1.80\) to 3.00. Energies in this paragraph are in \(k_BT_{\rm onset}\).

| Contribution to \(-d\ln\mathcal N/d(T_{\rm onset}/T_p)\) | fitted value |
|---|---:|
| Quartic coefficient, reconstructed from the count and frequency | +4.71 |
| Five times the dipole-frequency term | −1.43 |
| Residual slope of the count | **3.28** |

The dipole frequency increases by a factor 1.43 over just these six points. The five adjacent secants for the frequency correction change from −2.76 to −.70, whereas the corresponding total secants stay between 2.66 and 3.62. The RMS residual in natural log count is .047. Moving the start by one point gives 3.16 and 3.33. Including the entire high-temperature plateau gives a much poorer single line, slope 1.90 and RMS .643. Thus “independent of parent temperature” in this system means a useful cold-branch fit. The split is an inference from the published curves, not an independent measurement of their parent-energy covariances. In particular no microscopic prediction of 3.3 from the exponent four alone is possible.

### Dimension, model and protocol checks

For the 2D and 3D polydisperse glasses in Richard et al., I combined the low-frequency coefficients in Fig. 9a separately with the characteristic mode frequencies and the overlaid dipole frequencies of Fig. 9b. For each series constant normalization factors drop out of the slope. As a check I also fitted the published mode-based counts in Fig. 9c. Here the abscissa is \(0.6/T_p\) using that paper's crossover convention. Energy units are \(k_B T_{\rm cross}\).

| Data | temperature interval | from 9c | 9a × mode frequency to fifth power | 9a × dipole frequency to fifth power |
|---|---|---:|---:|---:|
| 2D | .20–.50 | 3.27 | 3.26 | 3.31 |
| 3D | .30–.60 | 4.49 | 4.50 | 5.29 |

Restricting both to \(1.2\le T_{\rm cross}/T_p\le2\) gives 3.46 and 4.51 from the mode scales, or 3.36 and 5.42 from the dipoles. Both dimensions exhibit cold depletion, with appreciable scatter in 2D. The fifth power amplifies small differences between frequency probes. These dimensionless slopes use the paper's own temperature scale. The glasses, fit windows, finite sizes and sensitivity of 2D frequencies to system size preclude attributing the differences to dimension alone.

For a check on changing the interaction I combined the dimensionless \(A_g\omega_0^5\) and \(\omega_g/\omega_0\) from González-López et al., Figs. 8 and 10a. Their temperature-dependent normalization cancels **before** differencing. A warm and a cold marker per cutoff give the following approximate ratios.

| interaction cutoff | warm and cold \(T_p/T_{\rm co}\) | count cold/warm | ratio for a putative energy \(3.3 k_BT_{\rm co}\) |
|---|---|---:|---:|
| 1.1 | .84, .52 | .72 | .087 |
| 1.2 | 1.10, .66 | .88 | .13 |
| 1.3 | 1.08, .72 | .84 | .22 |
| 1.5 | 1.06, .78 | .93 | .32 |

The result accords with the previously reported weak count dependence for much of that family. These are finite accessible intervals, including near-crossover points, and \(T_{\rm co}\) is obtained by the authors' potential-energy collapse. The table tests a proposed numerical extrapolation in those units. It does not exclude a deeper activated regime. The code propagates vertical marker uncertainty as a sensitivity bound. For instance, allowing three pixels per sticky-sphere ordinate changes the log ratio by at most about .26 with the horizontal calibration fixed. Uncertainties in the underlying mode estimates are additional.

Finally a prescribed preparation with conditional observables \(B_\beta,W_\beta\) depending explicitly on the starting temperature gives the correction
\[
 E_{\rm protocol}=\Delta_B+5\Delta_W
 -\frac{\langle\partial_\beta B_\beta\rangle}{\langle B_\beta\rangle}
 -5\frac{\langle\partial_\beta W_\beta\rangle}{\langle W_\beta\rangle}.
\]
For example, in an interrupted quench that waits at fixed bath temperature before minimizing, replace each observable by its conditional expectation after the waiting-time evolution. Even a temperature-independent waiting kernel can change the projected energy contrasts. If that evolution mixes, as the waiting time increases the conditional expectations approach constants and both contrasts tend to zero (for integrable dominated observables and positive limiting means). At finite waiting times the initial ensemble generally retains some memory. This gives a direct protocol test and precludes a universal positive formation energy across arbitrary histories. A ramp tied to \(T_p\) also has the explicit derivative terms. Ji et al. give evidence for finite-time barrier selection in a different glass protocol, which concerns the spectral coefficient and cannot by itself measure this corrected count.

The conclusion is conditional and falsifiable. A constant energy for this proxy requires a specific compensation of parent-energy fluctuations, while stiffening requires a mean energy bias. The measured slopes support approximate compensation in selected cold windows only. Neither a universal positive energy nor an exactly temperature-independent cost of making an individual excitation follows from them.
