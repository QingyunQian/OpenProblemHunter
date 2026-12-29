# Transient warming constrained by IGCC 2025 temperature and ocean heat records

## Answer and meaning of the range

I estimate an **observational compatibility envelope** within an explicitly defined two-layer model family. The modeled temperature is global surface air temperature. To use observed blended surface temperature as its historical proxy I allow a joint discrepancy budget including that difference, internal variability and observational error. Results for the 0.025 feedback grid are as follows.

| Change in response from historical calibration to CO₂ ramp | Compatible TCR (K) |
|---|---:|
| Fixed historical radiative damping and central doubled forcing | 1.256–1.951 |
| Radiative damping reduced by 0.30 | 1.387–2.286 |
| Radiative damping increased by 0.30 | 1.147–1.701 |
| Envelope of these three at central doubled forcing | **1.147–2.286** |
| Doubled forcing varies with historical forcing rank | 1.284–2.218 |
| Doubled forcing varies independently | **1.009–2.559** |

The rank-linked and independent cases both include all three pattern choices. The intervals report extrema over the stated family and tolerances. They carry no posterior weights or claimed frequentist coverage. A narrower estimate based on climate-model correlations or trends need not have the same endpoints.

## Reproducible constraints

Use the Indicators of Global Climate Change 2025 public archive, revision **0f2765dc2e96c98aebceb78fb12cd28fcfb9ac6f**. The verifier reads the annual global temperature series, the full-depth ocean inventory and its error column, and the annual total effective forcing series (best, 5th and 95th percentile). It checks the joint digest. For a read-only rerun, set the environment variable **CLIMATE_DATA_DIR** to a directory containing the five CSV files listed in the README under their original basenames. Otherwise it fetches the pinned data in memory.

* The observed means for 1971–1990, 1996–2015 and 2016–2025 relative to 1850–1900 are 0.4106, 0.8592 and 1.2558 K. Require each modeled change within 0.10 K. This is an explicit bounded nuisance model. For example any residual in that band can be represented by a decadal internal contribution of magnitude at most 0.075 K plus a blending or measurement contribution of at most 0.025 K. These are chosen sensitivity budgets, not estimates of a fitted variability distribution.
* Full-depth heat content at mid-1971, mid-2004 and mid-2024 gives successive globally averaged ocean uptake rates 0.4471 and 0.8429 W m$^{-2}$. Divide the inventory increment in joules by $4\pi R_E^2$ and interval seconds, using $R_E=6371$ km and 365.25 d per year. Propagating the two tabulated endpoint error scales in quadrature gives test widths 0.1324 and 0.1448 W m$^{-2}$. The intervals share an endpoint. I use both as simultaneous inequalities, without multiplying independent likelihoods or treating their margins as independent observations. I omit the final undated row of the inventory CSV.
* Model the ocean share of total heat uptake as 0.91, consistent in scale with the roughly 90% reported by Forster et al. The implied comparison is to stored heat in the whole two-layer system times this fraction. It avoids identifying ocean heat uptake with deep-ocean exchange alone.
* Interpolate the annual total forcing between the best series and the appropriate pointwise lower or upper series with weight $|z|$, using one coherent rank $z=-1,-0.75,\ldots,1$ for all years. This is a sensitivity model for time-correlated forcing error. It does not draw each year's extreme independently. Subtract the selected series' 1750–1849 mean and start its historical integration in 1750 at rest. Compute modeled anomalies relative to the same 1850–1900 window as observations. Natural forcing enters the historical run only.

## Dynamics and exact averaging

Use positive damping convention. With time in years, heat capacities in W yr m$^{-2}$ K$^{-1}$ and fluxes in W m$^{-2}$,
$$
 C\dot T=F-\lambda T-g(T-T_d),\qquad D\dot T_d=g(T-T_d).
$$
Hence heat storage is $CT+DT_d$, with derivative $F-\lambda T$. Historical parameters are
$$
 C\in\{5,7.3,10\},\quad D\in\{75,106,150\},\quad
 g\in\{0.45,0.73,1.05\},\quad
 \lambda=0.5,0.525,\ldots,2.5 .
$$
These span a standard two-layer calibration. Reject every tuple that violates any historical constraint. With the main tolerances there are 867 accepted histories before assigning patterns. The word “triples” in the output means groups of three pattern variants of the same history.

For a ramp from an unperturbed preindustrial equilibrium use $\lambda'=\lambda+d$, $d\in\{-0.30,0,0.30\}$ W m$^{-2}$ K$^{-1}$. The change represents unresolved differences in radiative feedback for the evolving spatial warming pattern. This is a scenario scale and does not transfer a historical-to-equilibrium pattern estimate directly to TCR. Set doubled-CO₂ forcing $F_2=3.93$ W m$^{-2}$ centrally. Consider the alternatives $F_2=3.93+0.47z$ and the independent range $[3.46,4.40]$. Transfer of an aggregate historical error to doubled CO₂ is uncertain, especially for aerosols. The linked case is a stress test of this dependence.

For a compound one percent annual increase, concentration relative to baseline is $1.01^t$ and logarithmic forcing gives $F(t)=F_2t/t_2$ with $t_2=\log2/\log1.01$. Continue the ramp through $t_2+10$. This implements the full twenty-year window centered on doubling.

Let $S=\mathrm{diag}(C,D)^{-1/2}$ and diagonalize
$$
 S\begin{pmatrix}\lambda'+g&-g\\-g&g\end{pmatrix} S
 = U\,\mathrm{diag}(r_j)U^\top ,\qquad w_j=U_{1j}^2/C.
$$
Both rates are positive. The surface impulse response is $\sum_j w_je^{-r_j t}$. For historical piecewise constant forcing replace $\lambda'$ by $\lambda$ and sum forcing jumps against the **integral** of the step response,
$$
 I(t)=\sum_j w_j\left[\frac{t}{r_j}+
 \frac{e^{-r_jt}-1}{r_j^2}\right],\qquad t\ge0.
$$
Take differences of these integrals for window averages. The corresponding stored heat from a unit step is $t-\lambda I(t)$. This also fixes the midyear heat-inventory comparisons. The ramp response is $F_2 I(t)/t_2$ by convolution. Averaging it analytically gives
$$
 {\rm TCR}=\frac{F_2}{t_2}\sum_j w_j
 \left[\frac{t_2}{r_j}-\frac1{r_j^2}+
 \frac{e^{-r_j(t_2-10)}-e^{-r_j(t_2+10)}}{20 r_j^3}\right].
$$
A second augmented matrix exponential verifies the endpoint calculations. Every weight is nonnegative so the two extreme doubled forcings suffice for the independent envelope.

## Endpoint witnesses and sensitivity

| Central-forcing extremum | $(z,d,\lambda,g,C,D)$ | Three temperature changes (K) | Two uptake rates (W m$^{-2}$) |
|---|---|---|---|
| Lower | $(1,0.30,2.325,1.05,7.3,75)$ | 0.4846, 0.8918, 1.1574 | 0.4695, 0.7368 |
| Upper | $(-0.25,-0.30,1.225,0.73,10,150)$ | 0.3171, 0.8786, 1.3487 | 0.4816, 0.9640 |

A 0.05 damping grid gave 1.152–2.254 K centrally. Changing the temperature tolerance from 0.10 to 0.075 K gives 1.190–2.153 K, while 0.15 K gives 1.105–2.591 K. Widening the heat margins by 50% at the original temperature tolerance gives 1.147–2.300 K. The tolerance on historical temperature and the pattern transfer both matter. The data do not by themselves select a unique pattern correction.

These bounds answer the compatibility question for a finite, physically motivated ensemble. They do not enclose every continuous parameter choice, forcing covariance, internal-variability history or climate model. A constant exchange coefficient and a fixed ocean fraction are simplifications. No estimate of a future emissions pathway or regional temperature is implied.
