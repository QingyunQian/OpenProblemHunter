# PC-3862 · Which geometry explains the street-length exponent?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Question tested.** I use the total street length alternative in PC-3862 and test several supply and coverage mechanisms in 11 national systems. The most accurate of the predictions using only independently mapped settlement data is that length scales like **built-up surface**, as expected under constant service depth per unit street and scale-invariant coverage efficiency. Its root mean squared error in national exponents is 0.0581. It still misses major differences. With measured intersection counts a spacing model reduces that error to 0.0153. The latter is a diagnostic using network topology, not an external prediction. It locates a large part of the failure of a standard supply model in the scaling of the number of sites served.

## Inputs

Use [Boeing's urban street network v3 data](https://dataverse.harvard.edu/api/access/datafile/11058506), the [variable definitions](https://dataverse.harvard.edu/api/access/datafile/11058507), [methods](https://journals.sagepub.com/doi/full/10.1177/23998083261446991) and [boundary documentation](https://github.com/gboeing/street-network-models). The file has 10,351 unique urban centres. Use every country with at least 100 centres of at least 100,000 residents in this file, retaining all its centres above or at that population cutoff. This yields 3,435 centres. The selection uses no street outcome. The same rule is used across systems, the Urban Centre Database 2025 (GHS-UCDB R2024A) polygons with primary country assignment. The conditional target is the exponent in a within-country log-linear fit.

Let $N$ be resident population, $A$ the urban centre polygon area in square km, $B$ built-up surface in square metres and $L$ total undirected street length in metres. The first three variables are from GHS. $L$ is from OpenStreetMap via the network data. $A$ includes interstitial spaces and is distinct from $B$. Spatial aggregation and city selection are shared, but none of these three settlement inputs is calculated from $L$. As a separate diagnostic take $M$ to be the number of street intersections using the 10 m topological consolidation. This quantity is measured independently of the length fit but uses the same underlying street map.

## Competing restrictions

Write $b_Z$ for the within-system slope of $\log Z$ against $\log N$, with intercept. $b_N=1$. In each mechanism below, intensity constants may vary between countries. The prediction requires their logarithms within a country to have zero slope against $\log N$. This is a falsifiable assumption. Each prediction follows by linearity of the regression slope.

1. **A hierarchy serving residents.** Divide the urban extent into four equal subcells at each scale and join each child to its parent centre. At level $k$ the $4^k$ links have lengths proportional to $\sqrt A\,2^{-k}$. Up to a last level $d$ the sum is proportional to $\sqrt A(2^d-1)$. With $4^d$ proportional to $N$, this gives leading length proportional to $\sqrt{AN}$ and predicted slope $(b_A+1)/2$. This uses a scale-independent number of residents per endpoint and a stable geometric factor. Equivalently, a bounded-degree network with a number of vertices proportional to $N$ and spacing proportional to $\sqrt{A/N}$ gives the same prediction. The [road-spacing estimate of Louf and Barthélemy](https://arxiv.org/pdf/1401.8200) already contains this dependence. Here the outcome is centreline length, with no lane-count multiplier.
2. **A hierarchy serving built sites.** If endpoint count instead scales with built surface, e.g. fixed footprint per service point, the same cost sum predicts $\sqrt{AB}$ up to units and constants. If the serviced extent is itself $B$ and endpoints track residents, the prediction becomes $\sqrt{BN}$. These are testable versions of the same mechanism. The hierarchy example idealizes roughly two-dimensional spreading. Rounding, nonuniform geography and detours are absorbed into the geometric factor only to the extent its log slope is negligible.
3. **Fixed reach.** Each metre of a street serves to depth $w$ on both sides. For a target surface $S$, coverage with utilization factor $q$ including overlaps and gaps gives $S=2wqL$. Fixed effective reach gives two distinct predictions, $b_L=b_A$ for blanket coverage and $b_L=b_B$ for coverage of buildings. The second can also arise in a hierarchy with both serviced extent and site count proportional to $B$. Exponents alone cannot distinguish these two microstructures.
4. **Size-only benchmarks.** $L\propto N$ and $L\propto N^{5/6}$. The second follows from resident spacing with the simple cost-balance scaling $A\propto N^{2/3}$, obtained by balancing per-person interactions proportional to $N/A$ against cost proportional to $\sqrt A$. See the [model review](https://arxiv.org/pdf/2111.08365) and [urban-scaling survey](https://arxiv.org/pdf/2404.02642). Testing the combined prediction does not require equating the reported polygon to every notion of developed land.
5. **Topology diagnostic.** Replace proportionality of $M$ to $N$ by its actual measurement. The spacing prediction is $(b_A+b_M)/2$. In fact
$$
 b_L-\frac{b_A+1}{2}
 =\frac{b_M-1}{2}+b_{L/\sqrt{AM}} .
$$
The first term directly tests the endpoint assumption. The second checks degree, spacing and stretch in combination. It need not vanish by construction. For example, subdivision with denser junctions along existing corridors can change $M$ at fixed length.

## Model checks

For each proposed positive predictor $P$, report the error $g=b_L-b_P$, estimated jointly as the slope of $\log(L/P)$. This includes covariance between the measurements. Uncertainty uses a paired delete-one-city jackknife. If $g_{-i}$ are leave-one-out slopes, use variance $(n-1)\sum_i(g_{-i}-\bar g_{-})^2/n$ and a pointwise 95% half-width from $t_{n-1}$. A sensitivity uses Bonferroni over eight predictions and eleven systems. Comparisons between countries use sums of jackknife variances under independence. These are descriptive reference errors under city resampling, not exact randomization intervals. Spatial dependence, uneven mapping quality and errors shared across cities can make them too optimistic.

For prediction of individual levels, estimate the country intercept as the average of $\log(L/P)$ on all other cities of that country. The held-out log error for city $i$ is $n/(n-1)$ times its full-sample demeaned log ratio. No coefficient of $N,A,B,M$ is trained on $L$. Average squared errors within countries, then equally across countries and take a square root. For exponents use equally weighted root mean square of $g$ and, separately, of $g-\bar g$. The latter measures country differences, ignoring any common bias. Equivalently its square is half the mean squared discrepancy in all ordered country contrasts including self-pairs.

| Country | n | $b_A$ | $b_B$ | $b_L$ | $b_M$ | $b_L-b_B$ ± half-width | $b_{L/\sqrt{AM}}$ ± half-width |
|---|---:|---:|---:|---:|---:|---:|---:|
| Bangladesh | 123 | .8092 | .9898 | .9546 | 1.1466 | −.0352 ± .0773 | −.0233 ± .0282 |
| Brazil | 172 | .8806 | .8894 | .8447 | .8465 | −.0447 ± .0273 | −.0189 ± .0117 |
| China | 1053 | .8635 | .8852 | .9034 | .9380 | +.0182 ± .0192 | +.0027 ± .0084 |
| Egypt | 115 | .8014 | .8054 | .7973 | .8298 | −.0080 ± .0262 | −.0183 ± .0262 |
| Indonesia | 203 | .9393 | 1.0230 | .9990 | 1.0548 | −.0240 ± .0199 | +.0019 ± .0137 |
| India | 960 | .8884 | .9809 | 1.1255 | 1.3461 | +.1446 ± .0312 | +.0083 ± .0092 |
| Mexico | 109 | .9009 | .9925 | .9378 | .9420 | −.0548 ± .0204 | +.0163 ± .0116 |
| Nigeria | 218 | 1.0861 | 1.2072 | 1.2322 | 1.3166 | +.0249 ± .0399 | +.0308 ± .0173 |
| Pakistan | 167 | .8222 | .9642 | 1.0385 | 1.2447 | +.0743 ± .0439 | +.0050 ± .0191 |
| Russia | 131 | .8427 | .8583 | .8161 | .7970 | −.0422 ± .0461 | −.0037 ± .0200 |
| United States | 184 | .9405 | .9645 | .9310 | .9164 | −.0335 ± .0214 | +.0026 ± .0076 |

| Predictor | Mean gap | Exponent RMS | Centered RMS | Held-out log RMS | Countries compatible, pointwise / adjusted |
|---|---:|---:|---:|---:|---:|
| $\sqrt{AN}$ | .0175 | .1052 | .1037 | .3731 | 3 / 5 |
| $\sqrt{AB}$ | .0375 | .0811 | .0720 | .3208 | 5 / 6 |
| $A$ | .0732 | .1183 | .0930 | .4053 | 3 / 7 |
| $N^{5/6}$ | .1285 | .1798 | .1258 | .4515 | 3 / 4 |
| $B$ | .0018 | .0581 | .0581 | .3067 | 5 / 9 |
| $\sqrt{BN}$ | −.0182 | .0859 | .0840 | .3267 | 2 / 3 |
| $N$ | −.0382 | .1315 | .1258 | .4376 | 3 / 4 |
| $\sqrt{AM}$, diagnostic | .0003 | .0153 | .0153 | .1124 | 8 / 10 |

## Which differences are explained?

The built-surface mechanism captures the Brazil minus Mexico contrast. Observed $b_L$ differs by −.09310. The discrepancy from the $B$ prediction is +.01006 (standard error .01726), versus −.08296 (.02156) from resident spacing. The topology diagnostic has discrepancy −.03523 (.00834) here. There is a material residual spacing or network-shape difference even after accounting for site counts.

For India minus the United States, the observed difference is +.19452. The resident model predicts −.02603, in the wrong direction. Its discrepancy is +.22055 (.02229). The built-surface discrepancy is still +.17809 (.01925). Substituting measured junction counts leaves just +.00574 (.00606). The difference of $b_M$ contributes about .215 to the change from the resident prediction. This is a concrete source of heterogeneity, potentially including heterogeneity of mapping completeness. For China minus India the observed −.22211 also has only −.00562 (.00635) unexplained by the topology diagnostic.

Within 100,000 to below one million residents, the exponent RMS errors for $\sqrt{AN},B,\sqrt{AM}$ are .1395, .0984 and .0211 (3,146 centres). At 200,000 or above they are .0855, .0370 and .0202 (1,702 centres). Excluding China or excluding India leaves $B$ the lowest-error settlement-only predictor in both comparisons.

Thus a common resident-demand hierarchy does not account for the national exponents in this data set. Coverage of built surface performs substantially better, and network site density explains much of what remains in several important contrasts. A universal coverage mechanism is also falsified by individual systems under the working errors. These are tests of specified scaling restrictions. They do not identify causal construction decisions or predict the number of mapped junctions from first principles. The analysis concerns the street-length alternative only. It makes no inference about patronage of particular amenities, the origin of built area itself, or the complete range of possible network mechanisms.

## Sources

[Boeing 2026](https://journals.sagepub.com/doi/full/10.1177/23998083261446991) · [Data and boundary documentation](https://github.com/gboeing/street-network-models) · [Indicators](https://dataverse.harvard.edu/api/access/datafile/11058506) · [Metadata](https://dataverse.harvard.edu/api/access/datafile/11058507) · [Louf and Barthélemy](https://arxiv.org/pdf/1401.8200) · [Mathematical-model review](https://arxiv.org/pdf/2111.08365) · [Urban Scaling Laws](https://arxiv.org/pdf/2404.02642)
