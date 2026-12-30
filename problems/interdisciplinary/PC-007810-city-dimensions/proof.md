# PC-7810 · A common-grid comparison of street and population dimensions in Morocco and Spain

**Partial result.** Partial same-estimator comparison only. Placement relative to the published 0.79–0.86 band is undetermined. The Spanish estimate misses the published value of about 0.82.

I distinguish maxima of cell averages from maximum building levels and give an explicit monotone sensitivity calculation and country-specific crossing thresholds.

## Measurements

I use [Boeing's urban street data](https://journals.sagepub.com/doi/full/10.1177/23998083261446991) and the [project's boundary files](https://github.com/gboeing/street-network-models). Take all urban centres in the Moroccan and Spanish GeoPackages with at least 130,000 residents by the accompanying v3 indicators, 26 and 41 centres respectively. This cut gives a comparison sample below the main large-city threshold. The boundary is the corresponding GHS-UCDB R2024A Urban Centre Database 2025 polygon, in the same world Mollweide equal-area coordinates in both countries. Each polygon was joined by numeric urban-centre ID. The number of included 100 m cells times .01 square km was checked against its reported area. The population $N$ and total undirected street length $L$ in metres are the corresponding published indicators. No length-population regression enters either dimension.

**Street dimension.** Read the OpenStreetMap-derived edges, project their vertices into the common grid, connect consecutive vertices and clip to the polygon. For square sides $s=100,200,400,800,1600$ metres count distinct squares touched by the lines. The algorithm traverses every vertical and horizontal grid crossing of each segment. Its starting box and each new box entered determine the occupied set. Duplicate directions have no effect. The origin is the upper left corner of the polygon bounds. At 200 m and above average counts over the four combinations of zero and half-box offsets. Keep the native 100 m grid at the finest scale. A fixed sub-millimetre translation breaks boundary ties. Denote the averaged count by $C_i(s)$.

**Horizontal population dimension.** On the same polygon and scales, use the centres of 100 m cells with positive [GHS-POP](https://registry.opendata.aws/ghs-pop/) 2020 population. Count occupied boxes $C_p(s)$ with the same offsets. Total mass divided by occupied boxes is the mean population in an occupied box. Its log slope is therefore the negative log slope of the count. For $C_i$ and $C_p$ take the negative least-squares slope of the log averaged counts against $\log s$ to obtain $d_i,d_{pp}$. All 67 cities gave $R^2\ge .9986$ for streets and $\ge .9974$ for horizontal population. These are effective finite-range slopes. The five nested counts are not independent observations of an infinite-scale fractal law.

**Vertical component.** Adapt the two-scale approximation in [Molinero and Thurner, Supplement Eq. 13](https://arxiv.org/pdf/1908.07470). On populated cells with a positive [GHS-BUILT-H](https://registry.opendata.aws/ghs-built-h/) 2018 average net building height $H$, use $h=\max(1,H/3\,{\rm m})$ as a continuous proxy for levels. Each such populated cell contributes once to the mean $\bar h$ and maximum $h_m$. The fraction of populated cells with a positive height exceeded .9996 in every centre. At side 3 m, approximating the population per level as the projected value divided by $\bar h$, and at side $3 h_m$ using the full projected value, gives the secant
$$
 d_p=d_{pp}+\frac{\log \bar h}{\log h_m},\qquad r=\frac{d_i}{d_p}.
$$
The horizontal power law is extrapolated for this vertical correction. Both countries have the same proxy and floor convention. This is an estimate of three-dimensional population geometry using measured height, not a census by floor. The largest 100 m mean need not be the tallest building. Populated cells are not individual building records. The relatively old height and population rasters are applied to a newer common boundary. As a check, polygon sums from the 2020 population grid divided by the published population range from .893 to 1.030 with median .976. The population and height products can share inputs. They do not use the street fit.

## Why the published band does not transfer directly

The maximum of cell averages is not a building-level maximum. Nor do I replace the mean and maximum levels by population power-law fits as in the supplement. Spain is a calibration check: 0.74970 here versus about 0.82 in the published comparison. The mismatch exceeds the distance of the Moroccan estimate from 0.79.

For a common multiplier $t$ on each $h_m$ at fixed mean height, the derivative of an individual ratio with respect to $\log t$ is
$$\frac{d_i\log\bar h}{[d_{pp}\log(th_m)+\log\bar h]^2}.$$
It is nonnegative and strictly positive for $\bar h>1$ and positive street dimension. Recomputing and averaging over the 500,000-plus subset, the Moroccan mean crosses 0.79 at $t=1.07718$ and reaches 0.79018 at 1.08. Spain reaches only 0.75438 at 1.08. Forcing the Spanish mean to 0.82 by this device alone would require $t=5.584$. There is no basis to transfer such a factor. Neither the sign of Morocco's displacement from the published band nor the appropriate height correction is established.

## Large centres

The table shows all centres above or at half a million. $v=d_p-d_{pp}$. The underlying box counts, height statistics, populations and lengths for all 67 are in [boxes.csv](boxes.csv).

| Centre | $N$ | $d_i$ | $d_{pp}$ | $v$ | $d_p$ | $r$ |
|---|---:|---:|---:|---:|---:|---:|
| Casablanca | 4577677 | 1.76078 | 1.81060 | .34318 | 2.15379 | .81753 |
| Rabat | 2094220 | 1.73677 | 1.76842 | .39405 | 2.16247 | .80314 |
| Fez | 1434234 | 1.76831 | 1.78616 | .48487 | 2.27103 | .77864 |
| Tangier | 1300223 | 1.77202 | 1.79630 | .46798 | 2.26428 | .78260 |
| Marrakesh | 1152690 | 1.73781 | 1.81171 | .46187 | 2.27358 | .76435 |
| Agadir | 926390 | 1.70584 | 1.77409 | .47668 | 2.25076 | .75789 |
| Meknes | 747784 | 1.71666 | 1.76809 | .44292 | 2.21101 | .77642 |
| Oujda | 609448 | 1.81880 | 1.82549 | .50061 | 2.32610 | .78191 |
| Kenitra | 588772 | 1.66307 | 1.69827 | .37991 | 2.07818 | .80025 |
| Madrid | 5680136 | 1.77425 | 1.85051 | .42897 | 2.27949 | .77835 |
| Barcelona | 3908361 | 1.76114 | 1.83186 | .53211 | 2.36398 | .74499 |
| Valencia | 1404208 | 1.76262 | 1.83509 | .41831 | 2.25341 | .78220 |
| Bilbao | 729221 | 1.66257 | 1.74810 | .50684 | 2.25494 | .73730 |
| Seville | 696192 | 1.73979 | 1.83381 | .56644 | 2.40025 | .72484 |
| Zaragoza | 624270 | 1.69446 | 1.80520 | .48284 | 2.28803 | .74057 |
| Málaga | 522826 | 1.73813 | 1.79728 | .55270 | 2.34998 | .73964 |

Neither the maximum of the Moroccan individual estimates nor the mean should be confused with an asymptotic plateau. The means at thresholds of 250,000, 500,000 and one million vary only between .78475 and .78925 in Morocco and .74962 and .76851 in Spain. The Moroccan 95% city-resampling band at 500,000 is .78475 ± .01466. It overlaps the lower end of the reported European range. The Spanish result differs from the paper's .82 benchmark, so a raw comparison to published European levels alone would confound geography with the estimation method.

## Matched comparison and sensitivity

Maximize the number of one-to-one country pairs with larger population at most 1.35 times smaller population, then minimize total absolute log population gap. This uses no dimension or length values. The six large pairs are Agadir–Bilbao, Casablanca–Barcelona, Fez–Valencia, Kenitra–Málaga, Meknes–Seville and Oujda–Zaragoza. The largest within-pair size ratio is 1.271 rounded up.

| Minimum population | Pairs | Morocco mean | Spain mean | Difference | 95% paired half-width |
|---|---:|---:|---:|---:|---:|
| 130000 | 23 | .76556 | .74060 | .02496 | .02012 |
| 250000 | 10 | .78847 | .74233 | .04614 | .01956 |
| 500000 | 6 | .78544 | .74492 | .04052 | .02928 |

Half-widths are paired sample standard errors times $t_{.975,p-1}$ for $p$ pairs. The point estimates are below .07. Even so, the large-pair upper endpoint .06980 is too close to .07 to claim a robust bound. Pair sampling does not include regional measurement biases. The question's European spread is a descriptive benchmark.

To assess smoothing of high buildings, double $h_m$ while holding $\bar h$ fixed. This is a sensitivity case, not a measured correction. Large-city means move to .82463 and .78533, and the large-pair gap to .04439. Requiring at least one expected resident per grid cell for the horizontal count gives means .79315 and .75783 and gap .03983. Omitting the coarsest or finest scale gives large-pair gaps .04258 and .03833 respectively. Thus the absolute answer relative to .79 changes under credible proxy variations. No such case shows a regional difference larger than .07.

## Same-city scaling test

Compare the large-city representative ratio $\bar r$ (arithmetic mean across cities) with the log-log least-squares exponent $b$ for $L$ on $N$ with intercept in the **same** sample. The comparison tests a common effective exponent. The model would also need a size-independent prefactor to pass. Recompute both quantities leaving out one city at a time. For any statistic $T$ the jackknife variance estimate is $(n-1)\sum_j(T_{-j}-\bar T_{-})^2/n$. Use a $t_{n-1}$ multiplier for descriptive 95% half-widths.

| Minimum | Country | n | $b$ | $\bar r$ | $b-\bar r$ ± half-width |
|---|---|---:|---:|---:|---:|
| 130000 | Morocco | 26 | .89451 | .76762 | .12689 ± .07912 |
| 130000 | Spain | 41 | .86694 | .74490 | .12204 ± .06931 |
| 250000 | Morocco | 13 | .77729 | .78729 | −.01000 ± .15092 |
| 250000 | Spain | 20 | .85383 | .74962 | .10421 ± .08975 |
| 500000 | Morocco | 9 | .73804 | .78475 | −.04671 ± .35109 |
| 500000 | Spain | 7 | .91429 | .74970 | .16459 ± .13370 |
| 1000000 | Morocco | 5 | .93558 | .78925 | .14633 ± .29582 |
| 1000000 | Spain | 3 | .74725 | .76851 | −.02127 ± 1.85449 |

For large Moroccan cities the estimate is compatible with the observed slope but has very little discriminatory power. Spain's large-city ratio underpredicts its slope under the primary proxy. The broader 130,000+ sample shows underprediction in both countries. Substitution of raster population for the street-length fit only gives large-city slopes .73754 and .92766. The threshold comparisons are correlated and exploratory. A high within-city fit quality does not imply the between-city prediction.

The [Brazilian centrality study](https://arxiv.org/abs/2502.12006) treats a distinct network observable. Here the contribution is a paired measurement using independent street and residential inputs and a test against the actual length exponent. National street coverage, raster averaging and limited large-city sample sizes constrain inference beyond these data. No conclusion about all of Africa is implied.

## Sources

[Molinero and Thurner, Supplement Eq. 13](https://arxiv.org/pdf/1908.07470) · [Brazilian centrality study](https://arxiv.org/abs/2502.12006) · [Boeing](https://journals.sagepub.com/doi/full/10.1177/23998083261446991) · [Code and UCDB input link](https://github.com/gboeing/street-network-models) · [UCDB input archive](https://drive.usercontent.google.com/download?export=download&id=1UrHub0mX0LwybpEOKmwHgEvUgrMj0C7y&confirm=t) · [Harvard Dataverse indicators](https://dataverse.harvard.edu/api/access/datafile/11058506) · [Indicator metadata](https://dataverse.harvard.edu/api/access/datafile/11058507) · [Morocco edges](https://dataverse.harvard.edu/api/access/datafile/10962149) · [Spain edges](https://dataverse.harvard.edu/api/access/datafile/10962235) · [GHS-POP](https://registry.opendata.aws/ghs-pop/) · [GHS-BUILT-H](https://registry.opendata.aws/ghs-built-h/)

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007810/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14249#issuecomment-8210788228) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e30754a66b53dc5c6c8492ff188be86bcc03e2a9/problems/interdisciplinary/PC-007810-city-dimensions) · [Sources and checks](README.md)
