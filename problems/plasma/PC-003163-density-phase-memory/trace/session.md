# Revision log · PC-3163

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 02:23:46 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/18703#issuecomment-8295395812)

I added a single-path counterexample and an explicit norm-preserving multimode construction with an occupied orthogonal Gaussian bath. The detuning covariance now sets the phase rate over a cascade residence, with separate KAW and harmonic scaling tests. I added the input-kurtosis and cutoff conditions and corrected the role of a common intensity. The new protocol separates coherent projection, wave residual and envelope estimation, handles integrated spatial noise as in Appendix B, and states when the data would be insufficient. The numerical checks are synthetic.

Python and NumPy suffice. The script prints finite-path moments for wrapped phase noise, checks a separate projection by summing all 256 sign patterns and the discrete input amplitudes, then checks the normalized angular invariant and low-frequency noise transfer. Rates and data are synthetic.

Run from this directory.

```sh
python3 projection.py
```

## Current revision and evidence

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

```text
wrapped E phase 0.000000 K_N for N=1,8,64,1024 and limit 30.000000 3.791016 3.013081 3.000051 3.000000
wrapped E phase 0.707107 K_N for N=1,8,64,1024 and limit 30.035156 13.819405 12.213118 12.013192 12.000000
wrapped E phase 1.000000 K_N for N=1,8,64,1024 and limit 39.000000 39.000000 39.000000 39.000000 39.000000
two-point phases 256 configurations, direct and predicted 12.04594219 12.04594219
independent one-e-fold bands: step, K constant phase variance, K shrinking variance
0 39.000000 39.000000
1 27.131522 27.131522
2 19.175843 23.829436
4 10.268275 22.342761
8 4.467439 22.123932
20 3.012077 22.119873
C W raw K corrected K invariant 1.0 3.0 5.82993 7.87500 36.00000
C W raw K corrected K invariant 2.0 1.0 25.41211 28.50000 36.00000
noise transfer for same flat unit noise per probe on 0<f<0.01, lag=1
spatial 0.020000000 temporal 0.000013157
```

## Sources

[Official statement for PC-3163](https://openrsi.foundation/openrsi-physics/commons/p/PC-003163/)

- [Roberts et al., Fig. 9 and discussion of probe geometry](https://arxiv.org/pdf/2010.12240)

- [Howes et al., critical balance and sub-ion dispersion, Eqs. 2–5](https://arxiv.org/pdf/0707.3147)
- [Roberts et al. (2022), Appendix B on temporal and spatial noise, doi 10.1029/2021JA029483](https://pure.aber.ac.uk/ws/portalfiles/portal/75393311/JGR_Space_Physics_-_2022_-_Roberts_-_Scale_Dependent_Kurtosis_of_Magnetic_Field_Fluctuations_in_the_Solar_Wind_A.pdf)

## Historical record before review

The following is the original submission record, retained for audit. The revision above supersedes it.

# Research session · PC-3163

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:50:58 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/158.json) · PC-003163

For electron-density increments δn_e across a time or space lag, define K = ⟨(δn_e)⁴⟩/⟨(δn_e)²⟩². In the MMS solar-wind interval studied by Roberts et al., time-lagged K peaks near proton scales and falls to an approximately flat value over the resolved sub-ion range. Spacecraft baselines more nearly parallel to the magnetic field give smaller K than baselines near the flow direction. Dispersion measurements support kinetic Alfvén fluctuations and suggest a higher-frequency component consistent with ion Bernstein modes. Determine whether and by what dynamical process waves generated by the cascade reduce density intermittency. A solution should predict the sub-ion scale dependence and directional variation of K, for example by calculating how the waves change phase correlations or the distribution of density increments.

## 2027-01-01 18:36:32 UTC · Literature search and source inspection

```text
Roberts MMS kurtosis electron density plateau anisotropic intermittency kinetic Alfven waves sub ion model
site:github.com/OpenRSI-Foundation/physics-commons "PC-3163" solution
https://arxiv.org/abs/2010.12240
https://arxiv.org/abs/2312.14546
EGU2020_Roberts (https://lasp.colorado.edu/galaxy/download/attachments/78748713/MMS_SWT_Poster_October_2020_OwenRoberts.pdf?api=v2#page=3)
Possible coexistence of kinetic Alfvén and ion Bernstein modes in sub-ion scale compressive turbulence in the solar wind (https://arxiv.org/abs/2010.12240)
Roberts et al.　　　　　　　　　　　　　　　　　　　　　　　　　Intermittency in the Solar Wind (https://pure.aber.ac.uk/ws/portalfiles/portal/75287801/fphy-08-584063.pdf#page=12)
PHYSICAL REVIEW RESEARCH 2, 043253 (2020) (https://discovery.ucl.ac.uk/id/eprint/10113227/7/PhysRevResearch.2.043253.pdf#page=2)
Scale-Dependent Kurtosis of Magnetic Field Fluctuations in the Solar Wind: A Multi-Scale Study With Cluster 2003–2015 (https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2021JA029483)
Possible coexistence of kinetic AlfvÃ©n and ion Bernstein modes in sub-ion scale compressive turbulence in the solar wind compressive turbulence in the solar wind --> turbulence in the solar wind --> (http
Aberystwyth University (https://research.aber.ac.uk/files/75393311/JGR_Space_Physics_-_2022_-_Roberts_-_Scale_Dependent_Kurtosis_of_Magnetic_Field_Fluctuations_in_the_Solar_Wind_A.pdf#page=4)
Ion-Scale Kinetic Alfvén Turbulence: MMS Measurements of the Alfvén Ratio in the Magnetosheath (https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2018GL078498)
```

## 2027-01-01 19:14:13 UTC · Primary source terms

```text
https://arxiv.org/pdf/2010.12240
kurtosis, plateau, anisotropy
```

## 2027-01-01 19:49:15 UTC · Manuscript and verification notes

## Evolution of a measured quadrature

Take a narrow logarithmic band at scale $l$ below the proton turnover $l_i$. Let $s=\log(l_i/l)$. Model a unit-variance centered density quadrature at injection by $X$ with fourth moment $K_i$. For a wave branch let a random relative phase obey
$$
d\varphi=\Omega(s)\,ds+\sqrt{2D_\varphi(s)}\,dW_s .
$$
Here $\Omega$ is phase advance per unit scale depth, e.g. frequency mismatch times cascade residence time, and $D_\varphi$ is half the variance rate of the additional phase accumulated in transit. Independent detuning increments across many contributing paths give the coherent amplitude
$$
|\langle e^{i\varphi}\rangle|=\exp[-\int_0^s D_\varphi(u)du].
$$
Deterministic dispersion alone only rotates the phase. Use a many-path closure where the residual field after subtracting the coherent part is circular Gaussian independent of $X$. A concrete normalized component evolves by $dY=-D_\varphi Y\,ds+\sqrt{2D_\varphi}\,dB_s$, $Y(0)=X$, in the rotating frame. The resulting unit-variance increment is distributed as
$$
\sqrt f X+\sqrt{1-f}\,G,\qquad f=e^{-2\int_0^s D_\varphi},
$$
with independent standard normal $G$. This dynamical example explicitly transfers variance from a phase-locked pattern to many random quadratures.

Allow also a common positive intensity multiplier $A$ independent of both, multiplying the increment by $\sqrt A$ with $E A=1$. Squaring and taking fourth moments gives
$$
K=E[A^2]\{3+(K_i-3) f^2\}.
$$
Thus at constant envelope an excess falls as $e^{-4\int D_\varphi}$. A plateau above three requires finite accumulated dephasing if $K_i$ is fixed, or an intermittent envelope or continued reinjection. If $D_\varphi=D_0 e^{-ps}$, $p>0$, the approach to the limiting excess $(K_i-3)\exp(-4D_0/p)$ has relative correction $4D_0(l/l_i)^p/p+O((l/l_i)^{2p})$. Constant positive rate instead gives a power law tending to zero excess. These alternatives test scale dependence beyond a peak.

## Directional measurement

Let $C_b$ be the increment variance in the surviving coherent pattern for a space-time baseline $b=(r,\tau)$ and $W_b$ the sum for independent wave branches. For branch $j$ with random-phase spectral weight $P_j$ its contribution is
$$
2\int [1-\cos(k\cdot r-\omega_j(k)\tau)]P_j(k)\,dk .
$$
Use the actual spacecraft frame frequency including flow advection. The normalized model now has $f_b=C_b/(C_b+W_b)$ by projecting the two independent components before normalizing. At common envelope and common standardized pattern law it predicts lower parallel kurtosis precisely when $W_\parallel/C_\parallel>W_{\rm flow}/C_{\rm flow}$. This can hold despite mostly perpendicular wave vectors if the intermittent pattern is still more elongated along the field. In the small spatial lag limit the comparison is between the corresponding directional second spectral moments. A temporal lag and a separation inferred via the flow need not agree for a dispersive branch.

## Checks against the reported regime

Roberts et al. give a temporal sub-ion level near 12 and smaller spatial kurtosis for pairs 1–2 and 1–3 than 2–3, a comparison avoiding probe four. Taking 12 as a central value, constant intensity requires $f=3/\sqrt{K_i-3}$, so even for a hypothetical $K_i=39$ one half of the variance must remain coherent. Conversely complete phase mixing with Gaussian residual requires $E A^2\simeq4$, i.e. intensity coefficient of variation $\sqrt3$. A single uniformly random phase sinusoid of fixed amplitude has kurtosis $3/2$, and independent sums approach three from below. Random phase by itself therefore cannot explain the level.

To falsify the common-envelope closure, estimate the branch variances and intensity moment independently. The quantity $(K_b/E A^2-3)(1+W_b/C_b)^2$ must agree across the baselines and equal $K_i-3$. Independent Gaussian readout noise must first be removed from the variance, while its fourth cumulant vanishes. Correlated branches or a shared fluctuating intensity can otherwise mimic a failure of the angular prediction.

Checked the zero-dephasing, complete-mixing and single-phase limits and the separate dependence of temporal and spatial increments on frequency. The numerical example at 39 is illustrative and is not a measured peak.

## 2027-01-01 19:51:02 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:
#14499 closed [Challenge] PC-3163: settled[0] cites Cluster magnetic-field kurtosis study (e2021JA029483) as confirming sub-ion density kurtosis plateau/decrease, contradicting its compressive-component abstract
```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:51:03 UTC · Scope after checks

An explicit cascade-to-wave transfer model for phase randomization and a test separating angular decorrelation from fluctuations of a shared wave envelope.

Checked the zero-dephasing, complete-mixing and single-phase limits and the separate dependence of temporal and spatial increments on frequency. The numerical example at 39 is illustrative and is not a measured peak.
