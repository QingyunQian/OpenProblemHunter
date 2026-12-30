# PC-14243 · Restricted phase bounds and a calibrated flare response test

**Partial result.** Conditional response tests and a restricted-class phase bound. No calibrated determination of the shared driver in the observed flare is obtained.

Fu et al. reported ordered lags consistent with heating and cooling. This work derives mixture-robust sector and serial attenuation bounds, quantifies the lag constraints and distinguishes compatibility from causal identification. I add an explicit rejection threshold for simultaneous spectrum and response errors.

## What is identifiable?

A driver here is an independent fluctuating **input** to a specified response system. A common clock, such as a wave modulating both reconnection and compression, may have several downstream paths. Counting independent inputs is different from naming a trigger. In particular, no universal classifier of the physical causes from the stipulated emission time series exists. Below I give exact tests within calibrated response classes, show why degeneracies persist, and apply the timing test to actual published numbers.

Write the detrended observations at angular frequency $\omega$ in a locally stationary epoch as
\[
 y=M x+n,\quad x=H_Q q+H_W w+\cdots.
\]
Here $x$ contains separate thermal and fast-electron observables in each resolved region, $M$ includes band, instrument, and time integration responses, $n$ includes measured background and noise. Use the Fourier convention in which a delay $d$ multiplies by $e^{-i\omega d}$. Linearization concerns small pulsations around possibly evolving bright backgrounds. If evolution is appreciable, fit causal time-domain kernels with their measured time dependence and propagate the actual sampling and detrending.

* In the energy-release model $q$ is the power modulation. A particle transport response gives the fast-electron signal, including residence and precipitation delays. A deposition kernel and direct heating give $q_{\rm dep}$. One linearized energy reservoir with cooling time $\tau>0$ obeys $\dot E+E/\tau=q_{\rm dep}$, giving $E=\tau q_{\rm dep}/(1+i\omega\tau)$. Evaporation, successive loop populations, conduction and cooling through a band's temperature range can require further stages or distributed delays. Neither an undelayed thermal curve nor its derivative is a general power proxy.
* In the pure plasma model $w$ changes density, temperature, magnetic field, viewing angle or particle transport at fixed injected power. For optically thin emission at fixed composition one has $\delta I/I=2\delta n_e/n_e+\delta V/V+(\partial\ln R/\partial\ln T)\delta T/T$ in a single zone of volume $V$ and band response $R(T)$. The last coefficient can be negative. A simple adiabatic compression predicts $\delta T/T=(\gamma-1)\delta n_e/n_e$ with Doppler phases fixed by the mode and observing position. Gyrosynchrotron response to field strength and angle can modulate fast-electron emission even for steady injection.

Estimate thermal contributions by spectral fits and spatially resolved emission measures. Fit fast-electron spectra and constrain transport independently, checking a genuinely nonthermal energy range. A band called hard X-ray need not be pure. Use positive count mixing for additive components, allowing signed **perturbation** derivatives where appropriate. Without independent column calibration, the transformation $M\mapsto MR^{-1},x\mapsto Rx$ for invertible $R$ already prevents general source separation.

## Decision rule and its proof

Use cross-spectra across repeated independent realizations at a common frequency and response, subtracting known noise covariance including correlations. With $G=MH$ fixed the signal covariance is $S=G C G^\dagger$ for positive semidefinite input covariance $C$. Its rank equals that of $G C^{1/2}$ by the null-space identity for a Gram matrix. A single scalar linear driver gives rank at most one, unit intrinsic pair coherence on nonzero responses and closing phase differences. Conversely a rank-one $S=\lambda vv^\dagger$ means every orthogonal projection to $v$ has zero variance, so all such fluctuations admit one effective input. Rank of $C$ itself follows if $G$ has full column rank. A single Fourier vector gives a rank-one outer product by construction and cannot be used for this test.

1. For a proposed one-input family, form $g=MH$ **before** comparing with data. Require a nonzero $g$ parallel to $v$ at every tested frequency, with the same physical parameters across the fitted range. Equivalently the power outside its span must vanish, and the reconstructed input must satisfy causal onset, energy and other independent constraints. This is necessary and sufficient for exact one-input reproduction of the varying component in that family. Test predictions on withheld channels or episodes. With uncertainties, search the full calibrated parameter region and jointly simulate noise, background trends, windows, red fluctuations and the period search. Reject only for a discrepancy outside the resulting tolerance.
2. To separate the two mechanisms, use calorimetry, not just hardness. In a tracked zone with outward loss $L$ (radiation, conduction and net enthalpy flux with consistent boundary work), reconstruct $\delta Q_{\rm dep}=i\omega\delta E+\delta L+\delta(p\dot V)$ for $\dot E=Q_{\rm dep}-L-p\dot V$. Count each boundary energy flux once. Compare the phase **and absolute size** to transported particle power and direct heating, including uncertainty in the low-energy cutoff. Independent repetitive injection and deposition, matching within this budget, with the pure plasma model excluded, select modulated energy release. A measured mode matching density, velocity and field perturbations and both emissions, with a power upper limit below that needed by heating, selects plasma modulation. A wave triggering modulated heating has both paths. With independent calibrated columns one can invert their amplitudes and test whether their residual innovations are independent in second order.
3. A second significant covariance direction after the fixed-response checks requires at least two linearly independent innovations. Assign them to distinct emitting processes only with spectral or spatial separation and a matching two-input model, e.g. an additional thermal oscillation with innovations uncorrelated with recovered injection. Varying delays, nonlinear harmonics, unresolved source motion and frequency averaging can all inflate the apparent rank. Conversely exactly locked drivers, or distinct responses projected onto the same column by mixing, are indistinguishable. Where several models pass, report the ambiguity.

The last case is a genuine impossibility. At one period any observed nonzero complex amplitudes can be produced by positive gains and causal delays modulo that period from a single sinusoid. They can equally be produced by separate phase-locked oscillations. A traveling compression sampled at successive locations and deposited heat with appropriately delayed responses can have these same gains and delays. Without restrictions on propagation, thermodynamics or energy, timing cannot decide among them, even with arbitrarily accurate phases. The paper on [intermittent hard and soft X-ray signals](https://arxiv.org/pdf/2607.05526) also motivates testing response stability by epoch.

## A test that survives unknown positive mixing

Consider prompt responses and any parallel mixture of positive single-reservoir responses. Fold their DC gains into nonnegative weights. Every $1/(1+i\omega\tau)$ lies in one quadrant for positive $\omega$. Thus **all** simultaneous band phasors, including any mixed reference, fit within a common quarter cycle, up to an arbitrary overall rotation. This remains true after any nonnegative instantaneous mixing. With additional propagation or waiting times spanning $\Delta$ seconds the sector expands to angle $\pi/2+\omega\Delta$. For $\Delta<P/4$, $P=2\pi/\omega$, it is still a convex cone and contains every positive sum. At larger spread one cannot use this convexity bound to infer still larger spreads.

Let $L$ be the shortest circular arc in seconds that hits each measured lag interval, including zero for the reference. A necessary lower bound on the spread is
\[
 \Delta\ \ge\ \min\{P/4,\max(0,L-P/4)\}.
\]
Indeed either $\Delta\ge P/4$ already or the cone bound applies. To compute $L$, advance the beginning of a shortest covering arc to a right endpoint of one of the target intervals, shrinking the arc if possible. From each such start, the first forward distance to a target is zero if already inside and otherwise runs to its next left endpoint. Minimize the maximum of these distances. The procedure includes phase wrapping. The quarter-cycle limit is sharp as a supremum using a prompt component and arbitrarily slow single pole. Negative temperature derivatives, serial cooling stages, frequency-dependent complex mixing and differing filter phases require separate treatment.

For $m$ passive first-order stages **in series** with no pure delay and a known prompt reference there is a different bound. At unwrapped lag $d$, $\phi=\omega d=\sum_i\theta_i$, $\theta_i=\arctan(\omega\tau_i)$, so $\phi<m\pi/2$. The normalized gain satisfies
\[
 |H|/H(0)=\prod_i\cos\theta_i\le\cos^m(\phi/m).
\]
This follows from concavity of log cosine and is attained by equal times. Amplitude and phase therefore furnish a joint rejection test once DC gains and lag branches are calibrated.

## Published flare and a finite-train check

[Fu et al., Fig. 4](https://arxiv.org/html/2606.10506v1) report these cross-correlation lags in the 02:02–02:20 UT X1.7 flare interval against RHESSI 12–25 keV, with a nominal 5.5 min pulsation.

|Channel|AIA 193|AIA 131|GOES 1–8 Å|AIA 94|AIA 335|AIA 304|
|---|---:|---:|---:|---:|---:|---:|
|Lag (s)|16|33|44|138|243|274|
|Quoted error (s)|16|13|12|13|14|12|

Under the paper's approximate conversion to phases, at $P=330$ s the shortest span is 225 s for central values, 198 s allowing one quoted error per lag and 171 s allowing twice each error independently. The simple parallel reservoir model fails even with unknown positive reference mixing. Twice the errors still require a delay spread of at least 82.5 s in its delayed extension. Further adding 12 s to every nonreference tolerance reduces the bound to 64.5 s. At 300 and 360 s with twice the errors the bounds are 66 and 90 s. These are sensitivity boxes, not confidence levels. The 16 s lag is below the reported AIA cadence. If the 274 s value is an unwrapped harmonic lag relative to a prompt signal, even four serial stages allow only about 0.00482 of their DC gain. This does not bound an unknown DC response or a different wrap.

A finite train's correlation maximum need not be its harmonic phase. As a separate constructive check use a small heating perturbation $\cos(\omega t)\exp[-t^2/(2(0.9P)^2)]$ on a steady background, a prompt reference, one exponential of time $\tan(16\omega)/\omega$ with seconds understood, and additional delays $(0,17,28,122,227,258)$ s. At 0.25 s numerical spacing the six full-record raw cross-correlation maxima occur 0.25 s before the tabulated central lags. The imposed delays fit the data by construction. This proves compatibility of those summary times with one finite-response input, without independently measuring those delays or reproducing the instruments' detrending. The verifier also checks the rank change under a known mixture.

Thus simple simultaneous passive cooling is tightly testable, while periodic release with substantial waiting or transport remains viable. Neither these peaks nor the paper's ordering alone establish the unique cause. The discriminating measurements above specify when a shared modulation, a particular path, or independent processes are identifiable. The phase bounds must be retested on actual common-frequency amplitudes before interpreting them as an observational exclusion.

## A calibration-dependent rejection threshold

If $h\ne0$ is a specified observed response vector at the tested frequency, put $P=I-hh^*/\|h\|^2$. Suppose the estimated signal cross-spectrum differs from its true value by operator norm at most $\epsilon$. A single input of spectral power $q$ with true direction vector $h+e$ and $\|e\|\le\delta$ implies
$$
\lambda_{\max}(P\widehat S P)\le\epsilon+q\delta^2 .
$$
Indeed the projected true spectrum is $q(Pe)(Pe)^*$ and orthogonal compression cannot increase error norm. For $\delta<\|h\|$ substitute $q\le(\lambda_{\max}(\widehat S)+\epsilon)/(\|h\|-\delta)^2$ by the reverse triangle inequality. Exceedance rejects this calibrated family. Passing does not establish common causation. The published lag summaries cannot supply these calibration inputs.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014243/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14151#issuecomment-8209996123) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/884e4072dae8df6d21728d86bb3e35c85154dd89/problems/plasma/PC-014243-flare-phase-test) · [Sources and checks](README.md)
