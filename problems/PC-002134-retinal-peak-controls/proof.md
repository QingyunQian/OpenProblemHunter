# Retinal heat-peak matching and chronological scores in one recording

Qingyun Qian and Huai-Ming Yu

## What can be identified

**Partial empirical reanalysis.** The new comparisons are the matched grid peaks and prediction scores in this recording. The latent representation below is established in [Wohrer (2019), Phys. Rev. E 99, 042147, Section II, Eqs. (4)–(9)](https://arxiv.org/pdf/1803.02598). We recall it to delimit what such comparisons identify.

Consider a recorded vector $X$ of binary spikes per interval, an observed stimulus-history label $B$ and a possibly unobserved common cause. An unconditional pairwise maximum-entropy peak, even with exact moments and every possible recorded subsample, cannot decide between recurrent interactions and a latent drive. The following construction shows this even with one scalar Gaussian auxiliary variable in a standard near-critical example.

Write spins $s=2X-1$. Any finite Ising law proportional to $\exp(h^\top s+s^\top J s/2)$ with symmetric $J$ has the following representation. Add a diagonal constant to make $J'=J+aI$ positive definite. Draw a Gaussian $Z$ with covariance $J'$ **tilted** by $\prod_i2\cosh(h_i+Z_i)$, then draw the spins independently with fields $h_i+Z_i$. Integrating gives the original law by the Gaussian moment generating function. For the Curie–Weiss coupling $J=\mathbf1\mathbf1^\top/k$ at critical scaling a single common Gaussian of variance $1/k$ suffices with the same tilt, without adding a diagonal. Equality is preserved under all marginalizations and identical fitting procedures. The construction can be applied separately for each history. Therefore no statistic of such equal-time draws can distinguish the two unrestricted explanations, even with infinite data. Independent population sizes constrain a *shared*, size-invariant drive only if that extra restriction is imposed.

A separating model prediction is a randomized clamp of spin $i$ to either sign with identical drive law, no feedback to the drive, and no direct action on other spins. In the latent independent model the change of any other mean is zero. In an equilibrating Ising interaction model with energies involving $i$ retained, the contrast at $j$ is
$2\operatorname{Cov}(s_i,s_j)/\operatorname{Var}(s_i)$
by binary regression, since clamping here samples the two conditional Gibbs laws. The predictions differ whenever covariance is nonzero. This tests these particular mechanisms. A nonzero response by itself establishes neither criticality nor a unique coupling graph. For $m$ independent bounded spin outcomes per arm, a union bound on the two Hoeffding inequalities gives absolute contrast error at most $\sqrt{8\ln(4/\delta)/m}$ with probability $1-\delta$.

## A restricted shared-input null with a finite-sample test

Compare to independent spikes across cells conditional on history and recording block, with exchangeable rows inside each stratum and independent strata. Condition on every cell count in each stratum. The exact null is independent uniform column permutations within strata. Let $Y_i$ denote the centered column in a stratum of size $a$, $s_i=Y_i^\top Y_i$. For $T$ the sum over strata and $i<j$ of $Y_i^\top Y_j$,
$$
E_0 T=0,\qquad
\operatorname{Var}_0 T=\sum_{b:a_b>1}\sum_{i<j}\frac{s_{bi}s_{bj}}{a_b-1}.
$$
A permuted centered column has covariance $s_i(I-\mathbf1\mathbf1^\top/a)/(a-1)$. Distinct pair scores are uncorrelated even when sharing one column by conditioning on that column. Thus no fitted nuisance rates or independent-pair approximation are needed. With positive standardized value $z$, Cantelli gives a one-sided tail bound $1/(1+z^2)$ **under this null**. Shared residual stimuli, adaptation and serial correlation can all defeat it. The test is directional and can miss compensating covariances.

## Recording and estimates

Use the original multi-electrode experiment of Despotović et al., taking the first 12 files in lexicographic repository order, with nested first 4 and 8. These are subsamples, not independent retinas. We use the binary stimulus values as recorded, without assigning polarity. Set a bit for at least one spike between adjacent stimulus timestamps (approximately 120 ms, final right endpoint included). Keep original frame indices 7 through 29998 inclusive. Strata are the index divided by 1500 rounded down and the current and preceding $h-1$ stimulus bits. At $h=0$ use blocks alone. All columns have the identical stimulus array. These controlled histories do not amount to exact repeats of the entire past.

Fit all binary fields and unordered pairs with the exact $2^k$ partition sum, minimizing mean negative log likelihood in nats plus $0.00005\|\theta\|^2$. This is a regularized pairwise fit. Report the maximum of $\beta^2\operatorname{Var}_\beta(E)/k$ on $0.01,0.02,\ldots,4$. Shuffle every column independently at $h=6$ using seeds 2134–2136 and refit. Use original frame indices below 15000 for training the predictive model and indices at least 15000 for testing **all** fits on unshuffled data. The shorter training control ends before 4500. Neither cutoff splits a shuffle stratum.

| cells | peak, data | peak, shuffles | $T/n$ at $h=0,6,8$ | $z$ at 6 | holdout bits per row, data vs shuffled training |
|---|---:|---:|---|---:|---|
|4|0.93|0.94|0.151146, 0.010541, 0.008549|12.445|−1.73113 vs −1.72865 to −1.72678|
|8|1.01|1.01|0.815712, 0.083316, 0.061217|36.977|−3.75540 vs −3.77638 to −3.77355|
|12|0.94|0.94|1.675405, 0.108709, 0.083639|34.919|−4.73142 vs −4.75901 to −4.75567|

Thus the location near one survives the destruction of simultaneous within-history pairing. For 12 cells the peak height 0.67474 lies within the three controls' range 0.67389–0.67521. At $h=6$ in the 12-cell population the one-sided Cantelli bound is below 0.00083. This rejects the **joint** conditional permutation null of cell independence, exchangeability within each stratum and independence across strata, for that comparison. It cannot identify which assumption fails. The fitted score comparison is descriptive. Neither procedure isolates cross-cell dependence from single-cell temporal structure. With 4 cells the small predictive contrast even reverses. Three controls are descriptive and not an estimate of a tail probability.

## Why dependence cannot be attributed to a particular mechanism

A finite negative control makes the interpretation concrete. In one even-sized stratum of $a$ bins, let two independent cells each pick a fair independent sign. Each fires only in the first half for one sign and only in the second half for the other. Each has count $a/2$ and constant marginal firing probability. There is no dependence between the two trains. Yet $T=\pm a/4$ with equal probability and the permutation standard deviation is $a/(4\sqrt{a-1})$. Thus the positive standardized statistic reaches $\sqrt{a-1}$ half the time. At $a=1222$ this is larger than 34.919. This example violates exchangeability. It illustrates logical ambiguity, without modeling the retina.

The short and long training intervals end just before frames 4500 and 15000. On the same later holdout the 12-cell scores are −4.79952 and −4.73142 bits per row. These are descriptive chronological scores. Training length, stimulus composition and position in time change together. In particular this difference is not a finite-sample bias estimate. We have no dependence-adjusted uncertainty estimate for the contrast. The three shuffled fits are controls, not independent recordings. A test targeting cell interactions would require a validated conditional process for each train preserving its temporal dependence and a calibrated comparison across independent trials or blocks. No such separation is claimed here.

## Reproduce

With Python, NumPy, SciPy and h5py, run the following in this directory using an empty data directory. The script downloads the twelve HDF5 files from the named commit. Check the digest against population.txt. The output columns are cell count, history length, normalized statistic, standardized statistic for the history rows. The fit rows give cell count, model, peak location, peak height, value at one, long and short training scores on the same holdout. Optimization and the grid comparison are numerical.

~~~sh
mkdir inputs
OPENBLAS_NUM_THREADS=1 python3 population.py inputs
~~~

## Sources

- [PC-2134](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2134)
- [Despotović et al., Encoding surprise by retinal ganglion cells](https://pmc.ncbi.nlm.nih.gov/articles/PMC11057717/)
- [Fixed public experiment files](https://github.com/retinal-information-processing-lab/encoding_surprise/tree/6e3dac158be782f00ee1c81a7b657115e444e9d3/data/original_exp/spike_times)
- [Extrinsic vs Intrinsic Criticality in Systems with Many Components](https://arxiv.org/abs/2309.13898)
- [Criticality and dynamical scaling in living systems](https://arxiv.org/abs/1712.04499)
