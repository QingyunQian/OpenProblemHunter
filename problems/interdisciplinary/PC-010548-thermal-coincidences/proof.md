# PC-10548 · Four-cell sensitivity of radiation, temperature and dryness coincidences near Los Angeles

**Partial result.** Partial regional false-alarm comparison of three observables only. The apparent radiation–dryness deficit is grid dependent. No independence verdict for ionospheric or ground electromagnetic monitors or earthquake prediction skill follows.

The new four-cell calculation holds the station, date mask, event exclusions and calibration algorithm fixed, changing only the satellite series. The reference column is checked against the archived panel.

## Region, data and target

Use daily observations for 1981–2019 at Los Angeles International Airport and, for the reference column, the nearest grid centre of the [NOAA Physical Sciences Laboratory daily interpolated OLR product](https://psl.noaa.gov/data/gridded/data.interp_OLR.html). The three scores before normalization are

- **R** — outgoing longwave radiation in W/m² at 35° N, 117.5° W, from the satellite-derived gridded field.
- **T** — daily maximum station air temperature in °F.
- **D** — negative daily mean station dew point in °F. A high score means dry air. Dew point is a moisture proxy and does not require dividing by a saturation function of the temperature channel.

The station variables and weather controls come from [NOAA NCEI Global Surface Summary of the Day](https://www.ncei.noaa.gov/access/metadata/landing-page/bin/iso?id=gov.noaa.ncdc%3AC00516), station 72295023174. The satellite and station measurements have different spatial footprints. The station channels share a site. These are candidate anomaly channels of the type investigated in [regional multi-parameter work](https://nhess.copernicus.org/articles/13/27/2013/) and [infrared anomaly analyses](https://www.mdpi.com/2072-4292/16/9/1542). Their use here is a test of joint noise. No claim is made about the geophysical origin of any alarm.

Define the target by the [USGS catalogue query](https://earthquake.usgs.gov/fdsnws/event/1/query?format=csv&starttime=1981-01-01&endtime=2020-01-09&minlatitude=31.25&maxlatitude=36.25&minlongitude=-121.25&maxlongitude=-116.25&minmagnitude=5&eventtype=earthquake). Use events classified as earthquakes with reported magnitude at least 5 in 31.25°–36.25° N and 121.25°–116.25° W. Use catalogue UTC dates and include a tail through the last follow-up period. The query gave 82 events on 61 dates. Exclude each observation date $d$ with an event on $d$ itself or in the following seven dates. Keep only complete days with valid station, satellite and [GFZ geomagnetic Kp](https://kp.gfz.de/en/data) observations. There were 14,244 complete days and 13,832 retained negatives.

The same date label, daily aggregation and fixed locations are used throughout. No clock-hour sweep is performed. Daytime heating is sampled by the daily maximum, and the other channels use daily summaries. US station summaries need not have identical UTC boundaries to the satellite day. A sensitivity calculation expands the exclusion interval to $[d-1,d+8]$. These are retrospective daily windows. Exact subdaily synchronization and real-time availability of all products are outside this design.

## Thresholds

Use 4,873 retained days from January 1981 through 23 December 1994 for calibration. Leave the last eight dates of 1994 out to keep the forward exclusion window out of the validation years. For each channel and calendar day estimate the mean and sample standard deviation on calibration days within ±15 calendar days using a 366-day circular calendar. Form the standardized anomaly $z$. Break exact ties by adding uniform noise in $[-10^{-10},10^{-10}]$ with fixed seed 10548. For each channel place the threshold midway between the 244th and 245th largest calibration anomalies. The nominal false-alarm fraction is 5% for each channel. The R, T and D thresholds are respectively 1.15885142, 1.92226577 and 1.75770026. The algorithm uses full precision.

Apply these fixed thresholds to the 8,951 retained days of 1995–2019. There are 1,190 R flags, 477 T flags and 442 D flags. Thus the actual out-of-time product null for a pair involving R is well above .25%. Using .25% alone would overstate dependence. Two additional comparisons separate dependence from this marginal shift.

1. **Equal fraction.** Rank each held-out channel on its own and apply the same rule of taking the highest rounded 5%, i.e. 448 flags per channel. Pair coincidences have no role in ranking. This estimates the joint upper tail at common empirical quantiles. The numerical validation quantiles are descriptive, not a prospective calibration.
2. **Annual updates.** Keep the original anomaly normalization and set each year's cutoff using only the preceding three calendar years' negative days, omitting December of the immediately previous year for a guard interval. Apply the same rounded 5% rule. This yields 547, 481 and 455 flags. This additional sensitivity permits drift while requiring all numerical cutoffs before the evaluated year.

The analysis is retrospective and was not preregistered.

## Null rates and uncertainty

For two binary flags on $n$ negative dates let $a,b$ be their counts and $j$ the number of coincidences. Compare $J=j/n$ with $U=ab/n^2$. For adjustment, form strata by calendar month, daily maximum of the eight three-hour Kp values at least 4, station mean sea-level pressure at least 1013.25 hPa, mean wind speed at least 6 knots and an indicator for any precipitation or mean visibility below 8 miles. No alarm score is a stratifier. The stratified product comparator is
$$
 C=\sum_s \frac{n_s}{n}\frac{a_s}{n_s}\frac{b_s}{n_s}.
$$
Indeed, independently reassigning one channel's flags to the days in stratum $s$ at fixed margins gives each of the other channel's $a_s$ flagged days probability $b_s/n_s$. This is the exact conditional mean for that randomization. The excess decomposes as
$$
 J-U=(C-U)+(J-C).
$$
$C-U$ is the contribution of varying flag rates across observed strata and $J-C$ the residual within them. Conditional cancellation in the aggregate does not imply independence in every stratum. Of 192 possible strata, 191 are occupied, only two by single dates. This is coarse adjustment. Within-stratum weather covariation and measurement changes can remain. The randomization defines a comparator, and is not used to assert exchangeability of daily data in a significance test.

For uncertainty delete whole calendar years from the validation panel and recompute the joint, marginal and stratified rates. For statistic $t$ use variance $(B-1)\sum_i(t_{-i}-\bar t_{-})^2/B$ with $B=25$ and 95% reference half-width $t_{.975,24}$ times the standard error. Use log ratios before interval construction. Keep the flags fixed in these deletions, so the intervals concern validation-day variability conditional on the thresholds. Also use $B=5$ successive five-year blocks to expose sensitivity to longer persistence. These exploratory pointwise widths do not include new calibration or sensor errors and are not exact confidence limits for dependent time series.


## Grid dependence

Read the two rows and columns bracketing the station and refit each OLR climatology. In each entry below the first number is radiation–temperature and the second radiation–dryness. All have 8,951 held-out dates. Equal-rate counts use 448 days per channel and are a retrospective diagnostic.

|N,W|fixed counts|fixed joint/product|equal counts|equal joint/product|equal joint/stratified|
|---|---|---|---|---|---|
|35,117.5|154 / 40|2.428 / 0.681|84 / 15|3.746 / 0.669|3.646 / 0.876|
|35,120|226 / 82|3.591 / 1.406|135 / 36|6.021 / 1.606|4.199 / 1.577|
|32.5,117.5|208 / 73|4.435 / 1.680|140 / 37|6.244 / 1.650|4.006 / 1.528|
|32.5,120|206 / 82|3.713 / 1.595|99 / 22|4.415 / 0.981|3.200 / 1.220|

The reference cell alone has a fixed-threshold radiation–dryness deficit. All three alternatives exceed the fixed-threshold product and also the stratified reference. Under equal rates the southwest cell is close to its unadjusted product but above its adjusted reference. A rule requiring the joint rate to stay below the product at every one of the four cells fails for both radiation pairs. The unchanged temperature–dryness pair has 79 equal-rate coincidences versus the product count \(448^2/8951\). Shared dates and spatial correlation preclude treating cells as independent replicates. Only the fixed and equal comparisons are extended here. The earlier annual rule was evaluated for one cell.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010548/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14259#issuecomment-8210792287) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/fbe7843d1a21fff9c5857d8665e4955250ff8052/problems/interdisciplinary/PC-010548-thermal-coincidences) · [Sources and checks](README.md)
