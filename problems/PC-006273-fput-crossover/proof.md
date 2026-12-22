# Finite-chain equipartition times and a signed equal-leg work budget

Finite-size numerical partial result. Neither infinite-chain convergence nor a unique redistribution mechanism is inferred.

## Revision and scope

### Comparison on a matched axis

Wang et al. (2024), Fig. 4(a) and the scaling discussion around Eq. (19), use a quartic term normalized by $4!$ rather than 4. Their dimensionless quartic variable is $6g$. Thus our eleven 2400-site abscissae correspond to $0.9,1.5,2.4,3.9,6,9.6,15,24,48,96,384$. Horizontal rescaling preserves slopes. Their plot compares sizes 2047 and 8192 and shows reference powers $-2$ and $-1/4$ at weak and strong interaction. Both protocols use 0.9 as the crossing level. We compare powers without fitting a vertical normalization or reading off uncertain individual markers.

Between matched abscissae 6 and 48 the measured time ratio at 2400 is $1033/302=3.42$ to two decimals, compared with 64 and $8^{1/4}=1.68$ extrapolating the two powers. From 48 to 384 it is $302/101=2.99$. The fitted intermediate exponent differs from the strong guide by $-0.370$ and the last fitted exponent by $-0.284$. These differences quantify finite-window curvature, without testing the asymptotic law. Our addition is a tabulated intermediate grid, phase intervals for individual crossings, the five-point larger-size and paired sampling checks, and a separately defined net-work budget.

The work channels below use equal allocation of mixed quartic potential energy. Reassigning a bounded mixed energy $B$ between bands shifts the integrated transfer by the corresponding endpoint difference $B(t)-B(0)$. Hence reversible storage can affect a finite crossing experiment. The sampled one-high versus three-high means are unresolved at $N=1330,g=4$ and $N=440,g=16$. We have not followed phase-controlled transfer at the largest sizes to their own crossings. The phase-only intervals for individual crossings do not give uncertainties for the fitted dependence.

## Scope and observable

We give finite-chain numerical estimates for the fixed-end ensemble in [PC-6273](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6273). Our estimates concern the intermediate range and carry both sampling and finite-size uncertainty. No scale separation or kinetic closure is imposed. The calculation does not determine a new asymptotic critical exponent.

Use coordinates and momenta multiplied by $\sqrt\beta$. Time is unchanged and now the quartic coefficient is one, with energy $Ng$. With $\omega_k=2\sin(k\pi/(2N+2))$, let $Q,P$ be orthonormal sine coordinates. Start with $(\omega_k Q_k,P_k)=(\cos\theta_k,\sin\theta_k)$ for $k=1,\ldots,N/10$ and zeros above that. All production sizes are multiples of ten. Rescale both by $s$ where $s^2=2Ng/(a+\sqrt{a^2+4bNg})$ and $a,b$ are the unscaled quadratic and quartic energies. This preserves the phase ensemble.

Trapezoid-average $(P_k^2+\omega_k^2 Q_k^2)/2$ on $[2t/3,t]$ for each realization, obtaining $B_k$. Write $H=\{k>N/2\}$, $U=\sum_H B_k$, $p_k=B_k/U$. We compute

$$
I(t)=\frac{\exp(-\sum_H p_k\log p_k)}{N/2}\frac{2U}{\sum_k B_k}.
$$

Thus the fraction uses the same *harmonic* modal energies in both numerator and denominator. Using the full conserved energy for the denominator can prevent the requested threshold even at equilibrium. We linearly interpolate the first crossing of 0.9 by the mean of $I$, without smoothing. The right endpoint advances by $1.44/(1+g)^{1/4}$. Three samples per endpoint increment allow both window boundaries to be represented exactly.

## Time as a function of coupling

The table gives times in bare harmonic units. The last column shown here is the main high-resolution curve. For interpolation use straight segments in $(\log g,\log t)$ between its nodes.

| $g$ | 440 | 1330 | 2400 | 95% phase bootstrap at 2400 |
|---:|---:|---:|---:|---:|
|0.15|3931|4065|4032|3827–4282|
|0.25|2753|2427|2431|2285–2612|
|0.4|1754|1926|1880|1660–2073|
|0.65|1346|1268|1421|1262–1593|
|1|1000|1009|1033|915–1095|
|1.6|800|706|849|791–917|
|2.5|539|565|610|556–670|
|4|442|356|420|383–485|
|8|386|293|302|260–346|
|16|181|240|221|195–244|
|64|115|113|101|82–143|

Equivalently, at 2400 a compression into three log-log fits is $1023g^{-0.688}$ on 0.15–1, $1065g^{-0.620}$ on 1–8 and $939g^{-0.534}$ on 8–64. They are separate regressions sharing boundary nodes. The maximum in-sample relative time deviations are 9.2%, 7.6% and 3.3%, respectively. At 1330 the corresponding powers are −0.725, −0.614 and −0.469. These data support a gradual flattening across the full range. The individual changes in slope are too small relative to sample and size variation to locate a sharp break. For example, the weak-limit inverse-square extrapolation anchored at 1 would predict a factor of 64 decrease to 8, whereas the measured factor is about 3.4.

## What carries the energy?

A frequency histogram alone cannot answer this. We use the exact work through the half-band cut. On each of the $N+1$ bonds write the strain as $l+h$, the contributions from the lower and upper sine modes. Allocate quartic energy to modes symmetrically, one fourth per leg in each monomial. Thus the current test uses the high-band energy

$$
{\cal E}_H=E^{(2)}_H+\tfrac14\sum_b h_b(l_b+h_b)^3 .
$$

This allocation adds to the total with its low-band counterpart. It removes reversible storage wholly within either band. It does not enter the threshold measurement. The harmonic equations give $\dot E_H^{(2)}=-\sum_b\dot h_b(l_b+h_b)^3$. Differentiation gives the signed power into the high band

$$
J=\tfrac34\sum_b(h_b\dot l_b-l_b\dot h_b)(l_b^2+2l_b h_b+h_b^2)=J_1+J_2+J_3 .
$$

The three terms have respectively one, two or three high wave numbers, irrespective of creation/annihilation signs. Purely internal quartets drop out exactly. Fixed-end bond modes have shape $\cos(k\pi(b+1/2)/(N+1))$. Multiplying cosines and summing selects signed sums of indices zero modulo $2(N+1)$ with the appropriate reflection signs. In particular, with only the first tenth occupied, even a sum of three of the initial indices cannot reach the upper half. The initial transfer must first populate intermediate modes. The one-high channel then permits three lower-band factors to feed a high mode. The three-high channel requires an already seeded upper band.

We integrated the three currents to a *common time* per coupling, the first sampled crossing at 440. Each entry is net work divided by conserved energy, averaged over independent initial phases. Parentheses denote one standard error on the last digits. Negative values mean return flow.

| $N$ | $g$ | one high | two high | three high | measured gain |
|---:|---:|---:|---:|---:|---:|
|440|0.25|0.504(50)|−0.078(27)|0.035(29)|0.460(4)|
|440|1|0.399(52)|−0.066(45)|0.128(21)|0.462(9)|
|1330|1|0.362(49)|−0.004(35)|0.108(35)|0.465(6)|
|440|4|0.399(71)|−0.051(48)|0.117(45)|0.465(6)|
|1330|4|0.264(46)|0.013(37)|0.177(45)|0.454(7)|
|440|16|0.303(45)|−0.052(31)|0.206(53)|0.457(9)|

The largest sampled mean is in the one-high channel, without uniform statistical separation. The three-high contribution becomes substantial, with overlapping errors at some points. The two-high channel carries little net positive work. At 1330, $g=1,4$, the high share is already 0.418 and 0.428 by a quarter of the integration time. The timing indicator also depends on the distribution inside that band. These net measurements cannot identify a microscopic redistribution mechanism.

A secondary diagnostic checks the interpretation of these channels. Rotate every $(\omega_k Q_k,P_k/\eta)$ through the same angle, with $\eta=(1+3g)^{1/4}$ a specified reference convention, and evaluate the instantaneous polynomial current on the rotated data. Its Fourier orders are $0,\pm2,\pm4$. The zero harmonic selects equal numbers of positive and negative amplitudes. It includes detuned terms. The other two select unequal numbers. For example at 1330 and $g=1$ the three integrated groups contribute −2.33, +2.09, +0.71 respectively in total-energy units. Large terms cancel. One cannot equate “two high” to the resonant two-in/two-out process, nor drop unequal-sign terms in this particular bare current budget. This split depends on the reference quadratures and includes reversible dressing. It is **not** a measurement of on-shell scattering rates. The multiplicity budget above is independent of $\eta$.

## Error tests and interpretation

Integration uses the symmetric fourth-order triple jump of drift-kick-drift with step $0.02/(1+g)^{1/4}$. Each primary row uses 24, 16 and 12 realizations respectively. We resample whole curves 1,000 times with replacement and recompute the first crossing, so time correlations stay intact. Intervals measure finite phase sampling only. Halving the step at 440 with 20 samples gives times 2840, 936, 434 and 168 at $g=0.25,1,4,16$, within the spread of the original runs. The transfer test samples every four steps and repeats a subset every two. The largest absolute closure discrepancy across the three tested endpoints and all realizations is below $0.00059Ng$. Closure checks the sum. Individual channels have the larger sampling uncertainties shown in the table.

The background includes [Wang et al.](https://ctp.itp.ac.cn/EN/10.1088/1572-9494/ad696d) on dressed-wave scaling, [the 2026 review](https://arxiv.org/abs/2603.23347), [finite-size double scaling](https://arxiv.org/abs/1802.07686) and a [weak kinetic-limit result](https://arxiv.org/abs/2605.19308). Our incremental results are the protocol-specific intermediate curve and the signed work budget measured on the nonlinear trajectories. They do not establish an infinite-volume convergence theorem or distinguish an effective higher-order resonance from a sequence of quartic interactions.

## Larger-size and paired-time checks

Ten new realizations per point at 6560 give 2779, 1018, 437, 197 and 116 for $g=0.25,1,4,16,64$. The effective slope from 1 to 4 is −0.610. At 0.25 the phase-only intervals at 2400 and 6560 miss each other. Allow about 15–20% variation for the central large-system curve, especially away from unity. This is a practical scale for discrepancies, not a simultaneous confidence bound. The largest sampled relative energy error over timing cases is $2.23\times10^{-5}$ (rounded).

To isolate quadrature error, subsample the *same* trajectories with and without two extra points per original interval. At 440 with 12 seeds at the five additional couplings above, the mean-curve crossing shifts by at most 0.11 time units. Changing the drift grouping between samples can change rounding and eventually the chaotic trajectories themselves. This explains why we also provide the paired subsampling files. For example the independently grouped dense run with 12 seeds crosses near 262 at 4, illustrating the broad timing variability visible in the main 440 confidence interval. See [all estimates](check_output.txt).
