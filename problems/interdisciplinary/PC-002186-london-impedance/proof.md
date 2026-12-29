# PC-2186. Separating cumulative roads from competing workplaces in London

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Empirical answer.** For 2011 census residence-to-work links between London zones, straight-line separation predicts attenuation better than either cumulative public road kilometres or cumulative workplace counts. The distance model beats roads in eight out of eight geographic holdouts and the main workplace proxy in seven. At comparable distance, greater road length predicts *more* links when entered separately. The positive attenuation expected of competing workplaces has weak and proxy-sensitive independent support. Thus neither cumulative quantity is an adequate single replacement for distance at this resolution. This is a test of the alternatives posed by [PC-2186](https://openrsi.foundation/openrsi-physics/commons/p/PC-002186/), limited to a specified interaction and city.

## Testable distinction

If the decay kernel were inversely proportional to the length \(L_i(r)\) of the street network inside an origin-centered disk, and \(L_i(r)\propto r^{D_{\rm infra}}\), it would have the exponent in the question. Substituting the number \(J_i(r)\) of competing sites would give a similar aggregate argument. But those explanations have an additional prediction if taken literally as mechanisms. At the same separation and after controlling for the origin and destination, greater intervening mass should attenuate an interaction. The test below allows a freely fitted power on each proxy, which is more generous than requiring an inverse first power. Equality of two fitted global exponents alone would not imply either mechanism.

## Data and independent variation

The response is a census commuter count between a zone of residence and a different zone of employment. Use [2011 WU01UK](https://data.london.gov.uk/dataset/place-of-residence-by-place-of-work-local-authority-29jjq), London worksheet D4:AI35. Its 32 zones merge Westminster and the City of London. Use area centroids in a fixed equirectangular projection at 51.5°N with Earth radius 6371 km from these [polygons](https://raw.githubusercontent.com/radoi90/housequest-data/master/london_boroughs.geojson). Merge the central polygons by adding their moments. Remove Richmond upon Thames as an endpoint because it straddles the river, keeping it in the supply surface. This gives 930 directed cells and 2,011,127 links. Use a simple bank indicator \(B\) as a control, one between opposite sides of the river and zero otherwise. The borough coding is explicit in the script. It is an approximate geographic control for crossing barriers of the kind described by [Transport for London](https://content.tfl.gov.uk/stt-socio-economic-year-2-final-report-may-2024.pdf), §§3.64–65.

For each origin \(i\) and destination \(j\), aggregate over zones \(k\) with \(r_{ik}<r_{ij}\), including the origin and excluding the target. This discretizes cumulative road and site mass at borough centroids. The common-origin baseline keeps both positive even for the nearest destination.

* Road mass is the total of publicly maintained road kilometres from [DfT RDL0202a, 2011](https://assets.publishing.service.gov.uk/government/uploads/system/uploads/attachment_data/file/71279/tsgb-2012.pdf), 14,800.1 km summed over 33 boroughs before merging.
* A site is one filled employment position, rather than one establishment. The main opportunity proxy uses only jobs of workers resident in the same zone or outside London. Subtract all within-London off-diagonal flows from the workplace totals on row 47, leaving 1,634,397 positions out of 3,721,231. This yields a lower-coverage but disjoint measure of opportunities, excluding all response counts even in held-out origin rows. Alternative weights below check the effect of this selection.

There is usable variation beyond the radial trend. After least squares removal of 1 km distance-bin effects and both endpoint effects, the log masses have residual standard deviations 0.138 and 0.274, with correlation 0.607. Thus each has sizeable residual variation after removing the other. Two illustrative matched comparisons, selected by the script without using counts, are

| Origin to destination | km | Cumulative road km | Competing positions |
|---|---:|---:|---:|
| Tower Hamlets to Newham | 5.149 | 575.9 | 111,945 |
| Southwark to Tower Hamlets | 5.361 | 1,218.4 | 120,877 |
| Merton to Sutton | 5.495 | 807.1 | 60,190 |
| Hammersmith and Fulham to Wandsworth | 5.352 | 830.9 | 345,927 |

In each comparison the distance gap is below 250 m and one mass differs by under 0.10 log unit, while the other changes by a factor over two or five. These examples illustrate the design. The estimates use the full matrix.

## Predictive comparison

For each origin model the distribution of workplace zones by
\[
 p_{ij}=\frac{\exp(b_j-\theta^\top F_{ij})}
 {\sum_{k\ne i}\exp(b_k-\theta^\top F_{ik})}.
\]
This conditions on the number of links leaving the origin. A separate attractiveness intercept per destination absorbs its overall draw, with the last fixed at zero. The columns are \(D=\log r\), \(L=\log L_i(r)\), \(J=\log J_i(r)\), and optionally \(B\). Positive coefficients mean attenuation. Fit by maximizing \(\sum y_{ij}\log p_{ij}\). The numerical score is the sum of feature residuals against the fitted counts and the negative Hessian the within-origin probability covariance of features weighted by departures. Newton steps with backtracking reduce loss until the largest absolute score is below \(10^{-4}\).

Partition origins by recursively halving at the median easting, northing, then easting again, forming eight groups of three or four. Leave out each entire group of origins, learn slopes and attractiveness intercepts from the remaining origins and predict the held-out distributions. The score is the equal-fold mean negative log probability per commuter in natural units. Coefficients below use all data. Their parenthesized uncertainty is a geographic deletion diagnostic, the population standard deviation across eight training estimates times \(\sqrt 7\). The nearby but unequal group sizes and overlapping training sets make these stability summaries, without a calibrated sampling interpretation.

| Predictors | Coefficients in listed order | Holdout loss |
|---|---|---:|
| D | 1.894 (0.145) | 2.52347 |
| L | 0.871 (0.074) | 2.57036 |
| J | 0.744 (0.062) | 2.57795 |
| D, L | 2.503 (0.300), −0.308 (0.122) | 2.52111 |
| D, J | 2.166 (0.452), −0.118 (0.157) | 2.52488 |
| D, L, J | 2.478 (0.332), −0.399 (0.278), 0.089 (0.277) | 2.52416 |
| D, B | 1.806 (0.143), 0.233 (0.103) | 2.52118 |
| D, B, L | 2.425 (0.268), 0.236 (0.102), −0.314 (0.113) | 2.51830 |
| D, B, J | 2.089 (0.447), 0.235 (0.105), −0.124 (0.155) | 2.52247 |
| D, B, L, J | 2.402 (0.307), 0.235 (0.098), −0.397 (0.261), 0.082 (0.268) | 2.52109 |

The paired loss penalties relative to distance alone are 0.04689 for road mass and 0.05448 for jobs, with fold scatter divided by \(\sqrt8\) of 0.01035 and 0.01004. The direct L versus J ranking is much weaker (gap 0.00759, scatter estimate 0.00696). The most useful incremental proxy is road mass with a negative decay coefficient. Adding it to distance and bank helps seven folds out of eight, though the mean gain is modest at 0.00288 with scatter estimate 0.00231. Adding both masses to that baseline yields only 0.00009 on average. The sign on roads is consistent with better accessibility at higher street supply. The data alone do not establish that causal mechanism.

## Proxy checks and limits

1. Instead use the geographically corresponding [2001 SWS103](https://data.london.gov.uk/dataset/borough-commuting-patterns-census-2001-2npwx) workplace counts of London residents including within-zone workers as a predetermined proxy. Job-only loss is 2.56609, worse than distance in all eight folds. The four-predictor fit gives road and job coefficients −0.564 (0.138) and 0.268 (0.139). Joint gain over distance and bank is 0.00510 with scatter estimate 0.00271. This supports some residual competitive effect of jobs under the older weights.
2. With all filled jobs in 2011 the corresponding coefficients are −0.523 and 0.223. This sensitivity check has information about response margins and is unsuitable as a blind prediction. Even so job-only loss is 2.56860.
3. To test the radial edge convention, add half of the destination mass in both cumulative sums. The one-variable losses become 2.56193 and 2.55690, both still worse than distance. The main four-predictor fit now gives −0.548 and 0.256 on roads and positions.

Cumulative lengths and workplace counts capture part of the distance trend when fitted alone. The independent sign and prediction tests above explain why a positive univariate exponent on either can be misleading. Finite city boundaries censor the disks, and centroid assignment, workplace selection, industry sorting, transit access and disclosure adjustments limit resolution. The comparison applies to these operational measures and this commuting system. It makes no universal claim about other interaction types or the existence of a fine-scale fractal regime.

This work shares the census parsing and centroid calculation with PC-2185. That study estimates temporal change. The new inputs here include public road lengths, disjoint and lagged position counts, matched-distance contrasts and out-of-origin tests of competing spatial mechanisms. For the model context see the [urban scaling review](https://arxiv.org/abs/2111.08365), [Molinero and Thurner](https://arxiv.org/abs/1908.07470), and [street centrality analysis](https://arxiv.org/abs/2502.12006). Credit for the underlying census data belongs to ONS and UK census partners via the Greater London Authority, with 2011 Crown copyright 2014. The transport figures are Department for Transport data. No source files are redistributed.
