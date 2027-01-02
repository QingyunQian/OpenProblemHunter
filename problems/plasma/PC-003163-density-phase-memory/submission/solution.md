# PC-3163 · Phase mixing in a populated wave bath and a directional kurtosis test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can cascade waves explain the sub-ion plateau in solar-wind density kurtosis?](https://openrsi.foundation/openrsi-physics/commons/p/PC-003163/)

**Partial result**

Projection after differential propagation through populated orthogonal modes gives an exact finite-path fourth moment and a large-path Gaussian residual. Under specified residence and linewidth scalings a bounded harmonic spread allows a finite phase budget, whereas fixed fractional KAW linewidth under critical balance gives continued decay. A common independent intensity preserves the directional ordering for super-Gaussian input.

A sufficient multimode mechanism for sub-ion suppression, rate predictions for two dispersive regimes, and a noise-controlled observational test.

This is a conditional theory with synthetic moment checks. The proposed mode separation and dephasing rates have not been measured here. A causal attribution for the MMS interval remains open.

## Why phase noise alone is insufficient

Let $s=\log(k_\perp/k_i)$ be scale depth from a proton-scale band. Work in a narrow band and follow a signed real density quadrature. Remove deterministic phase advance. If the sole input is a real random $X$, a single independent random phase gives $X\cos\varphi$. Its standardized fourth moment is $K_i E\cos^4\varphi/(E\cos^2\varphi)^2\ge K_i$ for nonzero output variance. For a uniform phase the factor is $3/2$. A stochastic phase equation by itself therefore cannot justify independent additive noise.

Here is a sufficient mechanism with an explicit extra energy reservoir. Take $N$ spatial paths or submodes within a packet and a normalized receiving pattern $u=(1,\ldots,1)^T/\sqrt N$. The coherent complex quadrature is $Z=X+iX'$ with independent centered equal-law parts of unit variance and fourth moment $K_i$. Take independent unit-variance-per-quadrature circular complex Gaussians $g_j$ independent of $Z$. Put
$$
z=uZ+(I-uu^*)g,\qquad
Y_N=u^*\mathrm{diag}(e^{i\varphi_j})z .
$$
The second term in $z$ represents already populated unresolved orthogonal wave quadratures. It cancels exactly at injection. Differential propagation destroys that cancellation. The phase rotations preserve total squared norm. This is mixing in the receiving projection, with no production of Gaussian energy from empty modes.

Take iid path phases independent of the amplitudes. Conditional on all phases put $m_N=N^{-1}\sum_j e^{i\varphi_j}$. The projection of the bath is circular Gaussian with per-quadrature variance
$$
\|u^*\mathrm{diag}(e^{i\varphi_j})(I-uu^*)\|^2=1-|m_N|^2.
$$
Consequently $\Re Y_N$ has the conditional law $(\Re m_N)X-(\Im m_N)X'+\sqrt{1-|m_N|^2}\,G$, with a standard normal $G$ independent of the amplitudes and phases in this representation. Its conditional variance is one, so cumulant addition gives exactly
$$
K_N=3+(K_i-3) E[(\Re m_N)^4+(\Im m_N)^4].
$$
For centered symmetric phase increments take $r=E e^{i\varphi_j}$ real. The law of large numbers and $|m_N|\le1$ give the limit $rX+\sqrt{1-r^2}G$ and $K=3+(K_i-3)r^4$. Common rotations of *all* paths do not mix in the bath. Neither finite $N$ nor arbitrarily correlated paths can be replaced by this limit without checking coherence. No Markov property of the projected process at multiple depths is needed.

## Rates from wave propagation during cascade residence

Partition the cascade into independent log bands of width $\Delta s$. Over a residence $T$ the relative phase increment of a path is $\int_0^T \delta\omega(t)\,dt$ after subtracting a packet-common phase. For stationary centered Gaussian detuning with covariance $C_\omega(t)$ its variance is $V=2\int_0^T(T-t)C_\omega(t)dt$. Thus $r=\exp[-\sum V/2]$ and $D_\varphi=V/(2\Delta s)$ as a band average. For exponential covariance of variance $\sigma_\omega^2$ and correlation time $t_c$,
$$
V=2\sigma_\omega^2[t_c T-t_c^2(1-e^{-T/t_c})]\le\sigma_\omega^2 T^2.
$$
This recovers the one-depth phase characteristic function of $d\varphi=\Omega\,ds+\sqrt{2D_\varphi}\,dW_s$ in the rotating frame. Independent band increments and Gaussian detuning are assumptions. Use a fixed physical band width, or a diffusion limit with $V$ proportional to $\Delta s$. Repartitioning the same correlated trajectory into arbitrarily short independent pieces would give an erroneous rate.

* For sub-ion, low-frequency kinetic Alfvén waves (KAW), use the asymptotic frequency magnitude $|\omega|\simeq |k_\parallel|v_A k_\perp\rho_i/\sqrt{\beta_i+2/(1+T_e/T_i)}$ in the regime of Howes et al., Eqs. 2–5. Estimate the differential width from the spread in this frequency across the packet, for example $\sigma_\omega^2\simeq\nabla_k\omega^T\Sigma_k\nabla_k\omega$ for small wavevector covariance at fixed plasma parameters. Include differential nonlinear detuning separately. Under critical balance $T|\omega|\sim1$ for one log interval. A fixed fractional width $\chi=\sigma_\omega/|\omega|$ and fixed $t_c/T$ then give roughly constant $V$ and continuing decay of excess. A finite budget requires extra narrowing, for example bounded absolute $\Delta k_\parallel$ while typical $|k_\parallel|$ grows and the perpendicular and plasma-parameter contributions to the fractional spread also decrease. A test is whether $\chi^2$ falls as $e^{-ps}$ with $p>0$. Critical balance alone does not predict such narrowing.
* For a component confined near one ion Bernstein harmonic $n\Omega_i$, the common carrier cancels. If the conditional frequency spread stays bounded by $\sigma_*$ while the residence inherited from the cascade shrinks as $T_0e^{-\zeta s}$, $\zeta>0$, the variance bound is summable over fixed-width bands. For example an advecting velocity increment scaling as $l_\perp^\alpha$ with $\alpha<1$ gives $T\sim l_\perp/\delta u_\perp$ and $\zeta=1-\alpha$. This route requires transfer on the advecting clock. Trapping for a fixed number of cyclotron periods, harmonic hopping with growing spread or coherent path correlations could invalidate it. The observed higher-frequency component alone establishes none of these rate assumptions.

Let $I=\int_0^s D_\varphi(v)dv$ and multiply the increment by $\sqrt A$ with a positive independent common intensity of $EA=1$, $M=EA^2$. Then
$$
K=M[3+(K_i-3)e^{-4I}].
$$
For $D_\varphi=D_0 e^{-ps}$ the excess over $3M$ tends to $M(K_i-3)e^{-4D_0/p}$ with relative correction $(4D_0/p)(l_\perp/l_i)^p+O((l_\perp/l_i)^{2p})$ at constant $M$. Constant $D_0>0$ instead gives a power law to $3M$. This is a scale-local prediction. A broad time-lag increment requires the corresponding filter and interband correlations.

## Directional prediction and a measurement protocol

Let $C_b$ and $W_b$ denote pre-envelope variances of the surviving pattern and the independent Gaussian residual for baseline $b=(\mathbf r,\tau)$. This step assumes one standardized coherent law with the same $K_i$ across the baselines in the chosen band. One way to realize it is to filter two independent spatial components of the mixed field with distinct angular spectra. For equal filters $F$ the contribution from a component with spectrum $P$ is
$$
2\int |F|^2[1-\cos(\mathbf k\cdot\mathbf r-\omega_{\rm sc}\tau)]P(\mathbf k,\omega_{\rm sc})\,d\mathbf k\,d\omega_{\rm sc},
$$
with the spacecraft-frame Doppler term included in $\omega_{\rm sc}$. Use only one frequency convention throughout. Apply this separately to the coherent and bath spectra, with their respective spectral normalizations *after* mixing. The unfiltered coherent variance fraction is $r^2$ in the normalized path construction. Do not multiply a measured coherent fraction by $r^2$ a second time.

For $C_b>0$, $f_b=C_b/(C_b+W_b)$, and $K_b=M[3+(K_i-3) f_b^2]$. If $K_i>3$, the prediction $K_\parallel<K_{\rm flow}$ is equivalent to $W_\parallel/C_\parallel>W_{\rm flow}/C_{\rm flow}$. For $K_i=3$ there is equality and for $K_i<3$ the ordering reverses. In particular isotropic dilution without a difference in these ratios cannot produce the ordering. At small spatial lag, division by $|\mathbf r|^2$ gives the filtered directional second spectral moment only if it is finite. Impose a common finite wavevector passband below spatial aliasing or a resolved electron-scale cutoff. A reduced spectrum proportional to $k^{-a}$ with $a\le3$ extending to infinity does not justify that expansion.

An independent baseline-common intensity held fixed across the two samples of each increment scales all kurtoses equally and cancels in
$$
(K_b/M-3)(1+W_b/C_b)^2=K_i-3 .
$$
It changes a test that incorrectly sets $M=1$. Asymmetric action on waves alone, envelope variation across a pair, dependence on the components, or different intensity statistics by baseline can break the normalized prediction.

A prospective test should avoid estimating its inputs from the kurtosis it is meant to predict.

1. Calibrate gains, clocks and spacecraft response on common intervals. Remove potential jumps and dust transients by predefined flags. Repeat excluding MMS4 because of the probe configuration discussed by Roberts et al. Keep the three other pairs for a direct comparison and use the full array only where calibrated. Use matched bandpasses, baseline lengths or the actual baseline kernels, and local field directions. Separate temporal lags from simultaneous spatial lags.
2. Estimate the cross-spectral matrix of instrumental noise from calibration or independent instrument residuals, with uncertainty bands. For a spatial pair the independent part contributes $\int |F|^2(N_{aa}+N_{bb})df$ over **all** admitted frequencies, including the low-frequency end. Subtract $2\Re N_{ab}$ inside the integral if correlated. For a single-probe time increment the weight is $4\sin^2(\pi f\tau)N_{aa}$. This transfers the logic of Roberts et al. (2022) Appendix B to density, without importing their magnetic noise amplitudes. Repeat with raised lower cutoff and check leakage of low frequencies through the window. If signal and noise are independent, correct both cumulants using
$$
K_{\rm sig}=3+\frac{\kappa_{4,\rm obs}-\kappa_{4,\rm noise}}
{(V_{\rm obs}-V_{\rm noise})^2}.
$$
The noise fourth cumulant is zero only for Gaussian noise or when independently shown to vanish. Reject unresolved variance differences and propagate calibration errors. Signal-correlated charging artifacts require separate modeling.
3. Estimate $C_b,W_b$ using second-order data on a training interval. In localized bands fit positive powers of a small number of templates to noise-subtracted cross spectra with array response $\exp(i\mathbf k\cdot\mathbf r_a)$ at probe $a$. Constrain plasma-frame ridges using measured flow, field, polarization and dispersion. A wave ridge alone need not be the incoherent bath. Use a separately observable upstream packet reference, for example the proton-band envelope and phase transported by a pre-specified triad phase relation. Fit its linear projection onto the receiving quadrature in demodulated packet coordinates. If the standardized reference really tracks the input, coherent variance is $|S_{bX}|^2/S_{XX}$ for the complex regression with proper quadratures, or squared covariance over input variance for a real projection. Measure the residual variance in the resolved wave templates after this projection. Test its lack of conditional dependence on the reference and its Gaussian law after envelope normalization. A noisy proxy gives a lower bound on explained variance absent correction. A four-probe array cannot identify arbitrary overlapping spectra. Require separable templates and a validated reference, mask aliases, and report non-identification when these checks fail.
4. Estimate $M$ by separate fast power averages $U,V$ in two disjoint, conditionally independent bath channels within the same slow packet, with noise biases removed. If $E(U|A)=uA$ and $E(V|A)=vA$ then $E(UV)/(EU\,EV)=M$. Use a third channel or repeated splits to check the common multiplier and conditional independence. Estimate $K_i$ from the injection quadrature with envelope removed. Obtain differential linewidths after removing advection and instrument broadening, and a residence estimate from packet transfer lags or the nonlinear clock. Use these to predict the depth dependence before comparing fourth moments in held-out intervals, with block resampling on packet timescales. Lack of reference or envelope separation is a failure of identifiability, not evidence for phase diffusion.

## Magnitude and limits of the comparison

Roberts et al. Fig. 9 and adjacent discussion report a temporal level around 12 and a higher value for pair 2–3 than pairs 1–2 and 1–3. If $M=1$, even a hypothetical $K_i=39$ requires $f=1/2$ for 12. If $f=0$, one needs $M=4$. These alternatives show why the plateau alone cannot identify a rate. The finite-path check gives 13.819 for eight independent wrapped-normal paths with $r=1/\sqrt 2$ and 12.013 for 1024, approaching 12. A separate exact enumeration of a two-point phase law checks the projection formula. The examples use synthetic amplitudes, not a reconstruction of the event.

## Verification

Python and NumPy suffice. The script prints finite-path moments for wrapped phase noise, checks a separate projection by summing all 256 sign patterns and the discrete input amplitudes, then checks the normalized angular invariant and low-frequency noise transfer. Rates and data are synthetic.

Run from this directory.

```sh
python3 projection.py
```

## Sources

[Official statement for PC-3163](https://openrsi.foundation/openrsi-physics/commons/p/PC-003163/)

- [Roberts et al., Fig. 9 and discussion of probe geometry](https://arxiv.org/pdf/2010.12240)

- [Howes et al., critical balance and sub-ion dispersion, Eqs. 2–5](https://arxiv.org/pdf/0707.3147)
- [Roberts et al. (2022), Appendix B on temporal and spatial noise, doi 10.1029/2021JA029483](https://pure.aber.ac.uk/ws/portalfiles/portal/75393311/JGR_Space_Physics_-_2022_-_Roberts_-_Scale_Dependent_Kurtosis_of_Magnetic_Field_Fluctuations_in_the_Solar_Wind_A.pdf)
