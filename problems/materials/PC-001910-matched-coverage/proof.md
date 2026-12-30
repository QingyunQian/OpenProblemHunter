# PC-1910 · Coverage sensitivity, pair regression and formula-only limits on JARVIS crystals

**Partial result.** Inconclusive matched-support benchmark. The improved model still misses a 0.10 eV/atom development target. General persistence of low error, a causal coverage effect and model-independent superiority remain unresolved.

The reviewer identified threshold and model dependence. I add a stronger trained pair representation, same-split composition control, sharp finite-support oracle limits, development errors at both sizes and all six threshold choices.

## Data and fixed choices

Use the [JARVIS-DFT 3D snapshot](https://jarvis-tools.readthedocs.io/en/develop/_modules/jarvis/db/figshare.html) dated 12 December 2022, 75,993 OptB88vdW structures. The verifier downloads [Figshare file 38521619](https://ndownloader.figshare.com/files/38521619) or reads 38521619.zip from the directory given by JARVIS_DATA_DIR, checks its SHA-256 and extracts the JSON in memory. These are relaxed structures and their own recorded formation energies in eV/atom. Both training and test use the database's native reference convention. Multiply both the predicted per-atom value and that same row's label by its atom count to get the two totals. The absolute difference divided by count is therefore the absolute residual in the script. There is no independent assignment of DFT energy to sites. This respects the identifiability issue in [the upheld challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/4734).

These are the historical choices. The new pair model and sensitivity tests below are post-review analyses.

1. Divide the species-count vector by its gcd. Permute the structures with at most four species using NumPy default_rng seed 93254. Take nested prefixes of 20,000 and 55,000 and the next 2,500 for development. Keep all crystals containing at least five elements whose reduced formula occurs at least twice. There are 463 structures from 157 formulas. Formulas cannot cross the training/test boundary. All test structures are fixed across fits.
2. Build a periodic directed graph including all nonzero image distances \(r\le4\) Å. For each atom \(i\), sum neighbour one-hot vectors with weights
\[
w_c(r)={1\over3}\min(1,2(4-r))\exp[-(r-c)^2/(2\cdot.46^2)],
\qquad c=1.9,3.0.
\]
Distances in this expression are in Å. The image bounds follow by multiplying the displacement by each reciprocal coordinate vector and allowing for the wrapped fractional offsets. The two sums \(h_{ic}\) are unchanged by translations, orthogonal transformations and permutations. Retain the central species and project each sum through the same fixed matrix of independent normalized seven-dimensional Gaussian species vectors, seed 5963, alphabetic element order. The coverage metric is Euclidean distance on these 14 coordinates for like central species and infinity for unlike species (an extended metric). These projections retain chemical sensitivity without uniquely encoding every geometrical environment.
3. On each development site measure the nearest distance to any site in the **55,000** training structures. Fix the threshold at the 75th percentile, 0.480139. At each size recompute every nearest neighbour in that actual training subset. Set \(p\) to the fraction of sites strictly exceeding this one threshold. The primary bins are \(p<.5\) and \(p\ge.5\), with finer quarter-width bins, left inclusive and the final bin including 1. Success means strictly below .10 eV/atom.
4. Use a random-feature message-passing network. Each site concatenates its central one-hot and its two **unprojected** incoming species messages to obtain \(y_i\). The hidden state is \([y_i,\tanh(y_iW+b)/16]\), with 256 fixed Gaussian units and bias standard deviation .35. Train a linear readout on mean-pooled states with an unpenalized intercept and ridge loss equal to summed squared residuals plus \(.015\|w\|^2\). Thus the prediction uses a learned readout of nonlinear local environments. Only the readout is optimized. The coverage projection is separate.


## Paired regression and a composition oracle

Keep the original site-distance score independent of the prediction model. The new columns count periodic directed neighbour pairs per atom with species sorted into unordered types, using six radial Gaussians of width .36 Å centred from 1.5 to 4.0 Å by .5 Å. Multiply by $\min(1,2(4.5-r))$ within 4.5 Å. Include fractions times ten. Fit by damped LSQR with damping .45, tolerances $10^{-7}$ and at most 500 iterations. The termination code and iteration count are retained. The same reduced formulas and random split are used everywhere.

On any matched support let $E_f$ be the multiset of labels of formula $f$. For any deterministic composition-only predictor, the minimum achievable sum of absolute errors if test labels were known is $\sum_f\sum_{y\in E_f}|y-\operatorname{median}E_f|$, by minimizing each piecewise linear term separately. The maximum achievable count below tolerance $\epsilon$ is the sum over formulas of the largest number of labels in an open interval of width $2\epsilon$. To compute it, sort and start at each leftmost included label, excluding its right endpoint at distance $2\epsilon$. A finite subset with strictly smaller span fits in an open interval. These two optima need not use the same predictors. This is an impossibility test, never a fitted benchmark.

## Out-of-sample results

| training rows | predictor | development MAE | lower p MAE and hits | higher p MAE and hits |
|---:|---|---:|---:|---:|
|20000|fractions|.4592|.2305 · 7/19|.2604 · 5/19|
|20000|graph|.3054|.3411 · 3/19|.3690 · 2/19|
|20000|pairs|.1685|.1230 · 8/19|.1283 · 8/19|
|55000|fractions|.4592|.3298 · 4/22|.3031 · 4/18|
|55000|graph|.2998|.3365 · 1/22|.2971 · 2/18|
|55000|pairs|.1224|.0812 · 19/22|.0872 · 13/18|

At quantile .75 the supports comprise 11 and 13 formulas. The formula oracle MAEs are .02022 and .03375 and hit limits 37/38 and 38/40. The pair predictor falls well inside both attainable ranges. For the smaller training set, quantiles .50,.60,.70,.75,.80,.90 give higher-p pair counts 1/1, 6/11, 7/11, 8/19, 8/13, 2/3. The old graph gets zero successes at every alternative threshold there. At the larger size, the pair model itself goes from 13/18 at .75 to 0/2 at .90. The changing denominators represent different matched supports. This audit uses test labels for reporting, not hyperparameter optimization. The structural model improves over these two baselines, but it is not an accurate-enough development model for a definitive transfer experiment.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001910/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13890#issuecomment-8207294118) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ec833355b999802746dd0a14da7a9ca25314a3e7/problems/materials/PC-001910-matched-coverage) · [Sources and checks](README.md)
