# PC-2186 · Sensitivity of London commuting predictions to radial controls and within-zone allocation

**Partial result.** This is a predictive sensitivity analysis. It identifies neither the infrastructure exponent nor a causal road mechanism.

Following the review, I withdraw the conditional road claim and cross two flexible baselines with three spatial resolutions. The census parsing is shared with PC-2185.

## Testable distinction

If the decay kernel were inversely proportional to the length \(L_i(r)\) of the street network inside an origin-centered disk, and \(L_i(r)\propto r^{D_{\rm infra}}\), it would have the exponent in the question. Substituting the number \(J_i(r)\) of competing sites would give a similar aggregate argument. But those explanations have an additional prediction if taken literally as mechanisms. At the same separation and after controlling for the origin and destination, greater intervening mass should attenuate an interaction. The test below allows a freely fitted power on each proxy, which is more generous than requiring an inverse first power. Equality of two fitted global exponents alone would not imply either mechanism.

## Data and independent variation

The response is a census commuter count between a zone of residence and a different zone of employment. Use [2011 WU01UK](https://data.london.gov.uk/dataset/place-of-residence-by-place-of-work-local-authority-29jjq), London worksheet D4:AI35. Its 32 zones merge Westminster and the City of London. Use area centroids in a fixed equirectangular projection at 51.5°N with Earth radius 6371 km from these [polygons](https://raw.githubusercontent.com/radoi90/housequest-data/master/london_boroughs.geojson). Merge the central polygons by adding their moments. Remove Richmond upon Thames as an endpoint because it straddles the river, keeping it in the supply surface. This gives 930 directed cells and 2,011,127 links. Use a simple bank indicator \(B\) as a control, one between opposite sides of the river and zero otherwise. The borough coding is explicit in the script. It is an approximate geographic control for crossing barriers of the kind described by [Transport for London](https://content.tfl.gov.uk/stt-socio-economic-year-2-final-report-may-2024.pdf), §§3.64–65.

For each origin \(i\) and destination \(j\), aggregate over zones \(k\) with \(r_{ik}<r_{ij}\), including the origin and excluding the target. This discretizes cumulative road and site mass at borough centroids. The common-origin baseline keeps both positive even for the nearest destination.

* Road mass is the total of publicly maintained road kilometres from [DfT RDL0202a, 2011](https://assets.publishing.service.gov.uk/government/uploads/system/uploads/attachment_data/file/71279/tsgb-2012.pdf), 14,800.1 km summed over 33 boroughs before merging.
* A site is one filled employment position, rather than one establishment. The main opportunity proxy uses only jobs of workers resident in the same zone or outside London. Subtract all within-London off-diagonal flows from the workplace totals on row 47, leaving 1,634,397 positions out of 3,721,231. This yields a lower-coverage but disjoint measure of opportunities, excluding all response counts even in held-out origin rows.

## Predictive comparison

For each origin model the distribution of workplace zones by
\[
 p_{ij}=\frac{\exp(b_j-\theta^\top F_{ij})}
 {\sum_{k\ne i}\exp(b_k-\theta^\top F_{ik})}.
\]
This conditions on the number of links leaving the origin. A separate attractiveness intercept per destination absorbs its overall draw, with the last fixed at zero. The columns are \(D=\log r\), \(L=\log L_i(r)\), \(J=\log J_i(r)\), and optionally \(B\). Positive coefficients mean attenuation. Fit by maximizing \(\sum y_{ij}\log p_{ij}\). The numerical score is the sum of feature residuals against the fitted counts and the negative Hessian the within-origin probability covariance of features weighted by departures. Newton steps with backtracking reduce loss until the largest absolute score is below \(10^{-4}\).

Partition origins by recursively halving at the median easting, northing, then easting again, forming eight groups of three or four. Leave out each entire group of origins, learn slopes and attractiveness intercepts from the remaining origins and predict the held-out distributions. The score is the equal-fold mean negative log probability per commuter in natural units.

## Vary distance flexibility and mass location separately

Use two further controls, $R=r$ in km or $Q=(\log r)^2$. For each of roads and jobs replace the centroid indicator by the fraction of each supplying polygon inside the disk, including fractions of both endpoint zones. This amounts to constant density inside each merged zone. Count lattice midpoints inside polygon rings by even-odd scanline intersection, then bin their distances from each origin centroid. Refining the lattice tests integration sensitivity under this allocation. It does not recover street coordinates.

| baseline | loss | gain from L at centroids | gain from L at 50 m | gain from L and J at 50 m |
|---|---:|---:|---:|---:|
|D,B|2.521183|0.002880|0.027529|0.033047|
|D,B,R|2.487245|−0.000513|0.001023|0.002910|
|D,B,Q|2.485354|−0.000669|0.000950|0.002618|

Gain is mean baseline loss minus mean augmented loss, refitting all coefficients within each training split. For DBQ the centroid L addition loses in all eight folds, while at 50 m it wins seven. With both masses added to DB the centroid gain is only 0.000090. At lattice pitches 200, 100 and 50 m the corresponding gains are 0.032692, 0.033114 and 0.033047. Over DBR they fall to 0.002808, 0.002927 and 0.002910. These increments are descriptive since the baseline comparisons were suggested after seeing the original fits.

I withdraw the interpretation of a stable conditional road effect. The flexible radial terms alone save over 0.033 relative to DB. Whether road length then helps prediction depends even on the treatment of mass within a borough. A network test would need actual street locations and an independent length-versus-radius measurement. Straight-line distance supplies neither.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002186/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14168#issuecomment-8210004409) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/2562f72e16a0c9bd8953ceced31416d08be4f192/problems/interdisciplinary/PC-002186-london-impedance) · [Sources and checks](README.md)
