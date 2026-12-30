# Transient warming constrained by IGCC 2025 temperature and ocean heat records

## Answer and meaning of the range

I estimate an **observational compatibility envelope** within an explicitly defined two-layer model family. The modeled temperature is global surface air temperature. To use observed blended surface temperature as its historical proxy I allow a joint discrepancy budget including that difference, internal variability and observational error. Results for the 0.025 feedback grid are as follows.

Let $b$ bound the absolute shift of radiative damping from historical calibration to the ramp (W m$^{-2}$ K$^{-1}$). Entries are lower and upper TCR extrema in K over compatible histories and **all** shifts $|d|\le b$. The columns specify how doubled forcing is coupled to uncertainty in historical forcing.

| $b$ | Central | Rank-linked | Independent |
|---:|---:|---:|---:|
|0|1.1315–2.4598|1.2668–2.2392|0.9962–2.7540|
|0.10|1.1000–2.6210|1.2316–2.3859|0.9685–2.9344|
|0.20|1.0703–2.8042|1.1983–2.5527|0.9423–3.1396|
|0.30|1.0421–3.0141|1.1667–2.7438|0.9174–3.3746|
|0.40|1.0153–3.2569|1.1367–2.9647|0.8939–3.6464|
|0.50|0.9899–3.5403|1.1082–3.2228|0.8715–3.9637|

These are sensitivity envelopes, with no assigned probability or preferred pattern budget. With discrete histories the intervening set need not be filled.

## Reproducible constraints

Use the Indicators of Global Climate Change 2025 public archive, revision **0f2765dc2e96c98aebceb78fb12cd28fcfb9ac6f**. The verifier reads the annual global temperature series, the full-depth ocean inventory and its error column, and the annual total effective forcing series (best, 5th and 95th percentile). It checks the joint digest. For a read-only rerun, set the environment variable **CLIMATE_DATA_DIR** to a directory containing the five CSV files listed in the README under their original basenames. Otherwise it fetches the pinned data in memory.

* The observed means for 1971–1990, 1996–2015 and 2016–2025 relative to 1850–1900 are 0.4106, 0.8592 and 1.2558 K. Require each modeled change within 0.225 K. [Forster et al., Fig. 8 and Table 5](https://essd.copernicus.org/articles/18/3889/2026/) report 1.26 [1.13, 1.36] K for 2016–2025. Centered on the unrounded series, a symmetric 0.15 K observation and proxy allowance contains this interval. Add a separately chosen 0.075 K for decadal internal variability by worst-case addition. The resulting last-window band [1.0308, 1.4808] contains [1.055, 1.435], the published interval expanded by the variability allowance. The verifier checks containment. I apply the same broad sensitivity budget to the other windows. It has no joint confidence interpretation with the heat constraints. The old 0.10 K screen alone cannot cover even the recent observed lower endpoint.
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
These span a standard two-layer calibration. Reject every tuple that violates any historical constraint. With the main tolerances there are 3,023 accepted histories before varying the damping shift.

For a ramp from an unperturbed preindustrial equilibrium use $\lambda'=\lambda+d$, $d\in[-b,b]$, $0\le b\le0.50$ W m$^{-2}$ K$^{-1}$. The change represents unresolved differences in radiative feedback for the evolving spatial warming pattern. No equilibrium estimate is used to select a ramp amplitude. The minimum retained historical damping is 0.85, so even the largest negative shift keeps both modes stable. Set doubled-CO₂ forcing $F_2=3.93$ W m$^{-2}$ centrally. Consider the alternatives $F_2=3.93+0.47z$ and the independent range $[3.46,4.40]$. Transfer of an aggregate historical error to doubled CO₂ is uncertain, especially for aerosols. The linked case is a stress test of this dependence.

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

**Why the continuous pattern interval is covered.** The evolution matrix is Metzler, so its exponential for positive times is entrywise nonnegative (add a multiple of the identity before expanding the exponential). Thus both temperatures are nonnegative during the ramp. Subtract the solution at $d_2$ from that at $d_1<d_2$. The difference solves the $d_1$ system with zero initial state and added surface input $(d_2-d_1)T_{d_2}(t)/C\ge0$, where the subscript denotes the shift. Time averaging preserves this ordering. Therefore for each history $i$ and permitted doubled forcing endpoints $F_i^\pm$, the overall lower endpoint is $\min_i F_i^- R_i(b)$ and upper endpoint $\max_i F_i^+ R_i(-b)$, where $R_i$ is the displayed ramp formula at unit forcing. This gives the function at arbitrary intermediate $b$ without interpolating the table. The independent matrix exponential checks every selected extremum.

## Endpoint witnesses and sensitivity at $b=0.30$

| Central-forcing extremum | $(z,d,\lambda,g,C,D)$ | Three temperature changes (K) | Two uptake rates (W m$^{-2}$) |
|---|---|---|---|
| Lower | $(1,0.30,2.475,1.05,10,150)$ | 0.4251, 0.7916, 1.0319 | 0.5487, 0.8487 |
| Upper | $(-0.75,-0.30,1.025,0.45,10,150)$ | 0.1934, 0.8617, 1.4763 | 0.3711, 0.8382 |

At this illustrative budget, halving the grid step from 0.05 to 0.025 changes the central range from 1.0477–2.9883 K to 1.0421–3.0141 K. On the finer grid the older 0.10 K screen gives 1.1466–2.2860 K and the 0.15 K screen gives 1.1052–2.5907 K. Widening both heat margins by 50% with the 0.225 K budget gives 1.0421–3.0956 K. Both the temperature tolerance and the pattern transfer materially affect the result.

These bounds answer the compatibility question for a finite, physically motivated ensemble. They do not enclose every continuous parameter choice, forcing covariance, internal-variability history or climate model. A constant exchange coefficient and a fixed ocean fraction are simplifications. No estimate of a future emissions pathway or regional temperature is implied.
