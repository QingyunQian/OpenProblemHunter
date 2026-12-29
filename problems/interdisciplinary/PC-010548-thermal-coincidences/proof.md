# PC-10548 · False coincidences of satellite radiation and station weather anomalies in southern California

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Answer.** On 8,951 held-out days without a target earthquake, with the marginal alarm rates equalized to 448 days per channel, high outgoing longwave radiation and high surface air temperature coincide on **84 days**, compared with about 22.4 under independence. High temperature and low dew point coincide on **79 days**. High radiation and low dew point coincide on **15 days**. Adjustment for season, weather and geomagnetic activity leaves large positive excesses for the first two pairs. Only the radiation–dryness pair has no observed excess over the product rule. This ordering also holds with thresholds fixed entirely from earlier years.

The equal-rate calculation is a retrospective comparison at a specified marginal operating point. The disjoint calibration and test calculation below fixes numerical thresholds in advance. I report both because the early radiation threshold drifts substantially in the validation period. The data do not establish that these channels predict earthquakes. The question addressed is dependence on negative windows.

## Region, data and target

Use daily observations for 1981–2019 at Los Angeles International Airport and the nearest grid centre of the [NOAA Physical Sciences Laboratory daily interpolated OLR product](https://psl.noaa.gov/data/gridded/data.interp_OLR.html). The three scores before normalization are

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

## Observed rates

All rates and excesses in the table are **percentage points of negative days**. Pair order is radiation–temperature, radiation–dryness and temperature–dryness.

| Rule | Pair | Joint days | $100J$ | $100U$ | $100C$ | $100(J-U)$ | $100(J-C)$ ± annual half-width |
|---|---|---:|---:|---:|---:|---:|---:|
| Fixed | RT | 154 | 1.72048 | .70847 | .72500 | 1.01201 | .99548 ± .48881 |
| Fixed | RD | 40 | .44688 | .65649 | .54010 | −.20961 | −.09323 ± .15340 |
| Fixed | TD | 80 | .89375 | .26315 | .41518 | .63061 | .47858 ± .37110 |
| Equal | RT | 84 | .93844 | .25050 | .25740 | .68794 | .68104 ± .39439 |
| Equal | RD | 15 | .16758 | .25050 | .19132 | −.08292 | −.02375 ± .09357 |
| Equal | TD | 79 | .88258 | .25050 | .39366 | .63208 | .48892 ± .36118 |
| Annual | RT | 98 | 1.09485 | .32839 | .33461 | .76646 | .76024 ± .31229 |
| Annual | RD | 18 | .20109 | .31064 | .21641 | −.10954 | −.01531 ± .12823 |
| Annual | TD | 73 | .81555 | .27316 | .37176 | .54239 | .44379 ± .27717 |

For equal rates, the RT excess is almost unchanged by stratification. The TD excess falls by about 23%. The RD deficit is largely absorbed by stratification. Relative to the equal-rate marginal null the ratios $J/U$ are 3.746, .669 and 3.523. Relative to the adjusted null $J/C$ they are 3.646, .876 and 2.242 with annual-block reference intervals [2.712, 4.902], [.452, 1.697] and [1.565, 3.212]. With the original fixed thresholds, $J/C$ is 2.373, .827 and 2.153 with intervals [1.936, 2.908], [.593, 1.155] and [1.484, 3.124].

**How close is close enough?** Combining each pair by logical AND lowers false alarms relative to either single channel. Only RD meets the product-rate budget in point estimates under all three rules. In the equal-rate sample the actual reduction relative to one channel is $448/84,\ 448/15,\ 448/79$ respectively, against an independence prediction of $8951/448$ (about twentyfold). For a looser criterion allowing up to twice the product rate, the annual-block upper reference limit of $J/U$ is below two for RD in all three calculations (1.015, 1.491 and 1.316). The other two pairs exceed twice the unadjusted product in all three point estimates. The uncertainty does not certify an exact product bound or probabilistic independence even for RD.

**Robustness.** Adding five-year epoch to the adjustment gives equal-rate residual excesses .62739, −.02008 and .46175 percentage points in 849 occupied cells. This finer comparison has 121 singletons, mechanically attenuating residuals. Month alone gives .68352, −.08974 and .60907. The expanded date exclusion with recalibrated fixed cutoffs leaves 8,907 test days and gives adjusted ratios 2.331, .852 and 2.185. Five-year-block half-widths for equal-rate adjusted excesses are .70376, .15727 and .53311 percentage points. They cover zero for all three. Thus the measured overrun is substantial, but statistical extrapolation to other decades is less secure than annual blocks suggest.

[Earlier work on combining different precursors](https://www.frontiersin.org/journals/earth-science/articles/10.3389/feart.2021.673105/full) already considers dependence, and individual-channel anomaly statistics have been reported. The increment is the measured negative-window coincidence rate relative to both product comparators, with matched marginal rates and disjoint-year calibration. These estimates apply to the stated region, thresholds and channels only. Sensitivity on earthquake windows, positive predictive value and alarm usefulness cannot be inferred from these negatives.

## Sources

[NOAA PSL interpolated OLR](https://psl.noaa.gov/data/gridded/data.interp_OLR.html) · [Daily OLR file](https://downloads.psl.noaa.gov/Datasets/interp_OLR/olr.day.mean.nc) · [NOAA GSOD documentation](https://www.ncei.noaa.gov/access/metadata/landing-page/bin/iso?id=gov.noaa.ncdc%3AC00516) · [LAX station file, 1981 example](https://www.ncei.noaa.gov/data/global-summary-of-the-day/access/1981/72295023174.csv) · [USGS catalogue API](https://earthquake.usgs.gov/fdsnws/event/1/) · [Catalogue query](https://earthquake.usgs.gov/fdsnws/event/1/query?format=csv&starttime=1981-01-01&endtime=2020-01-09&minlatitude=31.25&maxlatitude=36.25&minlongitude=-121.25&maxlongitude=-116.25&minmagnitude=5&eventtype=earthquake) · [GFZ Kp data](https://kp.gfz.de/en/data) · [GFZ source file](https://kp.gfz.de/app/files/Kp_ap_Ap_SN_F107_since_1932.txt) · [Matzka et al.](https://doi.org/10.1029/2020SW002641) · [Regional atmospheric study](https://nhess.copernicus.org/articles/13/27/2013/) · [Infrared anomaly analysis](https://www.mdpi.com/2072-4292/16/9/1542) · [Fidani](https://www.frontiersin.org/journals/earth-science/articles/10.3389/feart.2021.673105/full)
