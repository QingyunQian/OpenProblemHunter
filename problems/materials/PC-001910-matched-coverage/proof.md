# Matched formula tests of crystal error at low site coverage

## Data and fixed choices

Use the [JARVIS-DFT 3D snapshot](https://jarvis-tools.readthedocs.io/en/develop/_modules/jarvis/db/figshare.html) dated 12 December 2022, 75,993 OptB88vdW structures. The verifier downloads [Figshare file 38521619](https://ndownloader.figshare.com/files/38521619) or reads 38521619.zip from the directory given by JARVIS_DATA_DIR, checks its SHA-256 and extracts the JSON in memory. These are relaxed structures and their own recorded formation energies in eV/atom. Both training and test use the database's native reference convention. Multiply both the predicted per-atom value and that same row's label by its atom count to get the two totals. The absolute difference divided by count is therefore the absolute residual in the script. There is no independent assignment of DFT energy to sites. This respects the identifiability issue in [the upheld challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/4734).

The following choices were made before calculating test errors.

1. Divide the species-count vector by its gcd. Permute the structures with at most four species using NumPy default_rng seed 93254. Take nested prefixes of 20,000 and 55,000 and the next 2,500 for development. Keep all crystals containing at least five elements whose reduced formula occurs at least twice. There are 463 structures from 157 formulas. Formulas cannot cross the training/test boundary. All test structures are fixed across fits.
2. Build a periodic directed graph including all nonzero image distances \(r\le4\) Å. For each atom \(i\), sum neighbour one-hot vectors with weights
\[
w_c(r)={1\over3}\min(1,2(4-r))\exp[-(r-c)^2/(2\cdot.46^2)],
\qquad c=1.9,3.0.
\]
Distances in this expression are in Å. The image bounds follow by multiplying the displacement by each reciprocal coordinate vector and allowing for the wrapped fractional offsets. The two sums \(h_{ic}\) are unchanged by translations, orthogonal transformations and permutations. Retain the central species and project each sum through the same fixed matrix of independent normalized seven-dimensional Gaussian species vectors, seed 5963, alphabetic element order. The coverage metric is Euclidean distance on these 14 coordinates for like central species and infinity for unlike species (an extended metric). These projections retain chemical sensitivity without uniquely encoding every geometrical environment.
3. On each development site measure the nearest distance to any site in the **55,000** training structures. Fix the threshold at the 75th percentile, 0.480139. At each size recompute every nearest neighbour in that actual training subset. Set \(p\) to the fraction of sites strictly exceeding this one threshold. The primary bins are \(p<.5\) and \(p\ge.5\), with finer quarter-width bins, left inclusive and the final bin including 1. Success means strictly below .10 eV/atom.
4. Use a random-feature message-passing network. Each site concatenates its central one-hot and its two **unprojected** incoming species messages to obtain \(y_i\). The hidden state is \([y_i,\tanh(y_iW+b)/16]\), with 256 fixed Gaussian units and bias standard deviation .35. Train a linear readout on mean-pooled states with an unpenalized intercept and ridge loss equal to summed squared residuals plus \(.015\|w\|^2\). Thus the prediction uses a learned readout of nonlinear local environments. Only the readout is optimized. The coverage projection is separate.

## Results on common composition support

For each bin pair and each training size, take the **intersection** of formulas represented in both bins. Within that support each structure counts exactly once in its own bin. An extra comparison intersects those supports across training sizes. This last restriction still allows a particular crystal to cross the threshold between sizes.

| Training size | Formula support | Lower bin count | Lower MAE | Lower success | Higher bin count | Higher MAE | Higher success |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20,000 | 11 | 19 | .3411 | 3/19 | 19 | .3690 | 2/19 |
| 55,000 | 13 | 22 | .3365 | 1/22 | 18 | .2971 | 2/18 |
| 20,000 | 5 shared | 11 | .4233 | 0/11 | 12 | .4420 | 0/12 |
| 55,000 | 5 shared | 14 | .3598 | 0/14 | 9 | .3888 | 0/9 |

The median test \(p\) falls from .333 to .222 as training grows. The error comparison is sensitive to which formulas remain matched. To distinguish crystal weighting from a formula effect, also difference the two bin means **inside each formula** and average the differences with equal formula weights. At 20,000 the higher-minus-lower contrast is −.019 with a 4,000-resample formula bootstrap percentile interval [−.087,.047]. At 55,000 it is −.084 [−.165,−.015]. On shared support these become −.061 [−.184,.059] and −.081 [−.201,.038]. Formula counts are small and the intervals describe the empirical resampling distribution. They omit uncertainty from retraining and descriptor choice.

The output also lists every quarter-bin comparison with nonempty overlap. A line beginning with 4 gives the two zero-based quarter indices, number of shared formulas, then counts, mean errors and success fractions in the two bins, and finally the equally weighted formula contrast with bootstrap limits. For example, for quarters 2 and 3 only three formulas overlap at 20,000 and two at 55,000. Success in the highest quarter is 1/3 and 0/2 on those respective supports. No inference is made for a bin pair without overlap.

**Answer for this benchmark.** Small errors do occur even with at least half the sites poorly covered, for roughly one tenth of the high-bin crystals on the size-specific matched supports. They are absent on the much smaller support common to both contrasts. Neither a monotone coverage penalty nor dependable accurate extrapolation follows. Rare success at high \(p\) is a statement about a total divided by atom count. It does not distinguish local error cancellation from correct local physics. The model, projection, threshold, data snapshot and seeds specify the scope of the result.
