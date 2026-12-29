# PC-2185. Weaker distance dependence in London commuting, 2001–2011

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Result.** For residence-to-work interactions between different zones in Greater London, the fitted power exponent fell from **2.0235 to 1.8903**. The paired difference is **−0.1331**, with geographic block jackknife standard error **0.0380**. A separate model allowing a permanent effect for every directed pair gives **−0.0944** (SE 0.0342). This is evidence for weaker distance dependence over this interval. The data distinguish a temporal change in a fitted spatial interaction law from a claim that communication technology caused it.

## What is compared

Use the same Greater London footprint and the same 32-zone partition for both censuses. Use a directed link between a resident and a fixed workplace as the interaction, following the commuting option in [PC-2185](https://openrsi.foundation/openrsi-physics/commons/p/PC-002185/). A tie records a commuter, irrespective of the number of trips that person made. This measures one form of spatial interaction. It does not measure conversations between arbitrary pairs of residents.

The [2001 release](https://data.london.gov.uk/dataset/borough-commuting-patterns-census-2001-2npwx) is the London borough extract of Special Workplace Statistics SWS103. Its first 33 rows and first 33 numerical destination columns give the London counts. The [2011 release](https://data.london.gov.uk/dataset/place-of-residence-by-place-of-work-local-authority-29jjq) is WU01UK. On its London sheet the corresponding rectangle is D4:AI35. In both, rows are residence. The City of London and Westminster are one area in 2011, so sum their rows and columns in 2001 before deleting the diagonal. Exclude endpoints outside London and special non-geographical categories. The resulting matrices each have 992 directed cells with 1,790,290 and 2,086,834 link observations respectively. Excluding within-zone links removes the need for arbitrary distances within a borough and avoids counting home-links as origin-destination travel.

Apply the same [borough polygons](https://raw.githubusercontent.com/radoi90/housequest-data/master/london_boroughs.geojson) to both years. Project longitude and latitude to Cartesian kilometres by the equirectangular projection with standard parallel 51.5° and Earth radius 6371 km. Use polygon area centroids, weighting the merged components by area. All 992 centroid distances fall in our primary 2–50 km band (observed extrema 2.095 and 46.174 km). These are distances between representative points, independent of urban growth or changing route networks. We match named borough units, without inferring the original addresses or correcting any small internal boundary adjustments.

## Estimator

Write \(y_{ijt}\) for counts, \(x_{ij}=\log r_{ij}\) with \(r\) in kilometres. Estimate each year by maximizing the Poisson objective
\[
 \sum_{ij}\{y_{ijt}\log m_{ijt}-m_{ijt}\},\qquad
 \log m_{ijt}=a_{it}+b_{jt}-\gamma_t x_{ij}.
\]
This is a doubly constrained gravity fit. For an origin the model divides its count among alternative destinations with probabilities proportional to \(e^{b_{jt}} r_{ij}^{-\gamma_t}\). Free year-specific destination attraction and origin production control for changes in the margins. A histogram of travelled distances would mix this kernel with the changing distribution of opportunities. The power is an effective slope on the fitted band. Neither Poisson variances nor an exact power at all scales are necessary for this descriptive projection.

For each trial slope, alternately scale rows and columns of the masked kernel to the observed margins, starting afresh in each year and deletion fit. Stop when the maximum row error after column scaling falls below \(10^{-6}\) counts. Solve \(\sum x_{ij}(m_{ijt}-y_{ijt})=0\) by bracketing. These are all the score equations, and concavity makes their solution a maximum. Variation of log distances beyond additive row and column terms identifies the slope. For example, the two opposite links of a pair would require \(2\log r_{ij}\) to be additive in the two endpoints if log distance were absorbed by these effects, which would force equal products of distances across different matchings of a quadruple.

A second fit removes *arbitrary persistent directed-pair* effects before testing the change. Add \(\eta_{ij}\) to both log means and condition on each two-year total. Under the working Poisson model the share assigned to 2011 is then binomial with
\[
 \operatorname{logit}p_{ij}=A_i+B_j-\Delta\gamma\,x_{ij}.
\]
The same objective results from profiling \(\eta_{ij}\) out. Solve this score independently by Newton iteration. This permits, for instance, persistent low counts across a barrier irrespective of distance. It does not remove time-varying transport or sectoral changes.

## Uncertainty and sensitivity

For each statistic refit both years together after removing one zone, as both origin and destination. For a coarser spatial check bisect zones by centroid easting, then each part by northing, then each resulting part by easting. Delete each resulting block of four zones in turn. Use
\[
 s_J^2={(G-1)\over G}\sum_{g=1}^G (\hat q_{-g}-\bar q_{-})^2,
 \qquad G=32\ \text{or}\ 8 .
\]
These assess sensitivity to geographic sampling under a working model of comparable zone or block contributions. The full matrices are census tabulations. There is no assumption of two million independent random draws or known census sampling variance. Unobserved cross-block shocks, disclosure edits and coverage changes can lie outside these error estimates.

| km | Directed cells | 2001 | 2011 | Difference | Node SE | Block SE | Pair-adjusted change | Its block SE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2–50 | 992 | 2.0235 | 1.8903 | −0.1331 | 0.0316 | 0.0380 | −0.0944 | 0.0342 |
| 5–35 | 934 | 2.2903 | 2.1428 | −0.1475 | 0.0474 | 0.0463 | −0.1051 | 0.0368 |
| 8–30 | 780 | 2.4792 | 2.3399 | −0.1394 | 0.0463 | 0.0430 | −0.1173 | 0.0389 |
| 5–20 | 592 | 2.1073 | 1.9791 | −0.1282 | 0.0482 | 0.0474 | −0.0892 | 0.0376 |
| 15–45 | 584 | 2.4227 | 2.0853 | −0.3373 | 0.0857 | 0.0730 | −0.2944 | 0.0682 |

The 2–50 km block SEs for the individual levels are 0.2774 and 0.2635. Taking their difference *within the same deletion* is important. All single-block deletions give differences from −0.1573 to −0.1048 and pair-adjusted differences from −0.1225 to −0.0773. Dropping the merged core alone gives −0.1394 and −0.1139. Even equally weighted ordinary least squares on log counts with origin and destination effects, which puts much more emphasis on small cells, gives 2.3846 and 2.2611. All retained full-band cells are positive. Absolute slopes depend on band and weighting, while the sign of change is stable. At fixed attraction ratio, the fitted relative odds for an otherwise equivalent destination twice as far away increased by a factor \(2^{0.1331}\), about 1.10.

## Interpretation and scope

[ONS Table 14](https://www.ons.gov.uk/peoplepopulationandcommunity/householdcharacteristics/homeinternetandsocialmediausage/bulletins/internetaccesshouseholdsandindividuals/2013-08-08/pdf) puts household internet access at 36% in 2001 (UK) and 77% in 2011 (Great Britain). Survey and geographic coverage changed, so these numbers give broad context only. The sign agrees with weakening of distance dependence as connectivity spread. Two snapshots cannot identify a monotone annual trend, distinguish video from other internet use, or assign causality. In particular changes in economic geography, services or transit are alternative causes. The 2001 table covers employed ages 16–74 and the 2011 table ages 16 and up. The interaction definition stays fixed, but this difference in population coverage and the census disclosure procedures limit interpretation of the estimated change. No conclusion about a particular age cohort follows.

The [urban scaling review](https://arxiv.org/abs/2111.08365), [earlier commuting model](https://research.vu.nl/ws/portalfiles/portal/2471015/exponentialorpowerdistancedecay.pdf) and [London commuting report](https://www.london.gov.uk/file/325136/download?token=31zBxfiN) supply context for the question and model family. The harmonized two-year fits, paired deletion analysis and conditional change estimates above come from the accompanying script.

**Data attribution.** Office for National Statistics and UK census partners, distributed by Greater London Authority, London Datastore. The 2011 workbook identifies Crown copyright 2014. The code merges zones and estimates statistics. No source files are redistributed. Direct links and exact input checks are in [verify.py](verify.py).
