# Brown corpus rejection of an independent Zipf–Mandelbrot sampler under refitting

[The review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9022#issuecomment-8103387898) reports an unsplit top-100 lag-one Q near 44.6, correlations around 0.9 or higher between split and unsplit residuals, and a top-ten mean square hundreds of times the predicted scale. A common deterministic fit error survives resplitting. The excess cannot be interpreted as a newly predicted fluctuation law.

## Model and split

Fix a dictionary of $`V`$ types. For costs $`c_j=\log(j+\beta)`$, $`\beta>-1`$, maximize Shannon entropy with fixed mean cost. The Lagrange multiplier for cost gives

```math
p_j=(j+\beta)^{-\alpha}/Z,\qquad \alpha>0,\qquad
 Z=\sum_{i=1}^V(i+\beta)^{-\alpha}.
```

Strict concavity gives uniqueness for the corresponding interior cost. The unknown assignment of types to costs is fixed. The additional hypothesis under test is independent sampling from these probabilities. Equivalently, uniform strings conditional on total cost receive equal canonical weights, which factor over tokens.

Split each token by a fair independent coin. Conditional on half totals $`n_A,n_B`$, under this null the label counts $`A,B`$ are independent multinomials. This independence is under repeated draws of the text. Repeated splitting of a *fixed* count vector only measures sensitivity to the split. Rank by decreasing $`A`$ with uniform ties, write $`\pi_r`$ for the type at rank $`r`$ and $`Y_r=B_{\pi_r}`$. Include all dictionary types even when absent. Fit $`(\alpha,\beta)`$ by maximizing the nominal multinomial likelihood $`\sum_r Y_r\log p_r`$ in this noisy order, as a diagnostic estimator rather than a latent-permutation likelihood. Use

```math
D_r=\log(Y_r+1/2)-\log(n_B p_r(\hat\alpha,\hat\beta)+1/2).
```

The half-count only keeps the residual finite at zero. The likelihood uses raw counts.

## Rank-resolved prediction

Write $`n=n_B`$ and $`L(z)=\log(z+1/2)`$. Let $`\mu_i`$ and $`s_i^2`$ be the binomial $`(n,p_i)`$ mean and variance of $`L(Z)`$, and $`C_{ij}`$ the covariance of $`L(Z_i),L(Z_j)`$ under trinomial probabilities $`(p_i,p_j,1-p_i-p_j)`$ for $`i\ne j`$, with diagonal $`s_i^2`$. These are finite one- and two-dimensional sums. If the fitted curve is held fixed externally, the rank effects on the log counts are exactly

```math
\operatorname{Var} L(Y_r)=E_\pi s_{\pi_r}^2+
 \operatorname{Var}_\pi\mu_{\pi_r},\qquad
 \operatorname{Cov}(L(Y_r),L(Y_s))
 =E_\pi C_{\pi_r\pi_s}+\operatorname{Cov}_\pi(\mu_{\pi_r},\mu_{\pi_s}).
```

The expectation over $`\pi`$ uses multinomial $`A`$ and independent continuous tie keys. Thus a randomly reassigned rank has both counting variance and a probability-mixture variance.

For *refitted* residuals define $`d(y)`$ by the same fitting and subtraction rule as above. With $`\mathcal M(y;n,q)`$ the multinomial mass,

```math
m=E_\pi\sum_{\sum y_i=n}\mathcal M(y;n,p_\pi)d(y),\qquad
 \Sigma=E_\pi\sum_y \mathcal M(y;n,p_\pi)d(y)d(y)^T-mm^T .
```

This finite-sample prediction for every rank and pair of ranks includes rank mistakes, estimator covariance and zeros. The checker estimates it by drawing both halves and refitting on every draw. In particular the diagonal of the sample covariance of the 999 residual vectors estimates the entire rank-variance curve. The entries can be pooled in rank bands to reduce noise.

There is a useful analytic check at well-separated ranks. In the limit of negligible permutation errors and large expected counts, let $`P=\operatorname{diag}(p)`$ and let $`X`$ have columns the two centered score vectors, $`-\log(j+\beta)`$ and $`-\alpha/(j+\beta)`$ with their $`p`$-means removed. Linearizing the score equations subtracts $`X(X^TPX)^{-1}X^TP`$ applied to the raw log residual. The leading covariance becomes

```math
\Sigma\simeq n^{-1}\left[P^{-1}-\mathbf1\mathbf1^T-X(X^TPX)^{-1}X^T\right].
```

This follows by applying that residual projection on both sides of the multinomial log covariance. It predicts correlations even under independence. It assumes interior identifiable parameters, fixed dictionary and reliable ranks. I use simulation in the poorly separated tail.

## Empirical split

To keep dictionary choice independent of the measured frequencies I fix the 4096 most frequent ASCII letter runs from the NLTK Gutenberg collection, with alphabetic tie breaks. The test data are the 500 files of the Brown corpus. Lowercase, remove the final part-of-speech tag on each Brown token, split on nonletters and condition on membership in this external vocabulary. This tests an exact law for that specific dictionary. It is a separate empirical test of the split-sample phenomenon reported for the American National Corpus.

The [count vector](counts.txt) suffices to reproduce everything with [check.py](check.py). For optional reconstruction, place [brown.zip](https://raw.githubusercontent.com/nltk/nltk_data/gh-pages/packages/corpora/brown.zip) and [gutenberg.zip](https://raw.githubusercontent.com/nltk/nltk_data/gh-pages/packages/corpora/gutenberg.zip) alongside [extract.py](extract.py) and run `python3 -IB extract.py`. It checks both file hashes before reading. No text or token strings are required in the archived vector.

The seed-12965 split gives $`n_A=390666,n_B=390709`$, fitted $`\alpha=1.13777,\beta=1.61953`$. The fit uses bounded numerical optimization in $`(\alpha,\log(1+\beta))`$ with ranges $`[.1,3]`$ and $`[-3,6]`$. For each band below I average the predicted **per-rank** variance and compare the mean squared residual (MSE) with its simulated distribution, which includes squared bias. The simulated null uses the fitted parameters to generate tokens but estimates both parameters anew on every replicate.

| ranks | mean predicted variance | predicted MSE | 95th percentile of band MSE | observed MSE |
|---|---:|---:|---:|---:|
|1–10|.0000945|.0000996|.0001986|.04244|
|11–25|.0004136|.0004208|.0008931|.00486|
|26–100|.002452|.002454|.003245|.004994|
|101–500|.01476|.01492|.01700|.02245|
|501–2000|.07798|.08170|.08850|.08537|
|2001–4096|.15238|.15662|.16665|2.51141|

For the first $`k`$ ranks center the residuals within that block and compute the lag-one autocorrelation $`c_1`$ with full sum of squares denominator. Use $`Q=k(k+2)c_1^2/(k-1)`$. The fitted Monte Carlo null serves as calibration since raw white-noise asymptotics ignore rank mixing and fitting.

| $`k`$ | $`c_1`$ | $`Q`$ | null 95th percentile | null draws at least as large |
|---|---:|---:|---:|---:|
|25|.370|3.843|5.952|118/999|
|50|.525|14.642|7.969|1/999|
|100|.544|30.490|6.828|0/999|

The first two ranks have predicted residual covariance about $`-1.22\,10^{-5}`$, illustrating the fitting effect. Across 48 additional empirical splits the middle 80% of the top-100 $`Q`$ values ran from 25.27 to 31.94. The 25-word diagnostic alone is much less decisive. The simulated exceedances are plug-in diagnostics, not exact composite-null probabilities.

## A finite rejection independent of the fit

There is a separate conservative check against the whole independent maximum-entropy family. Construct binomial Clopper–Pearson intervals on half B for each of the 4096 fixed labels with tail probability $`.01/(2V)`$ on each side. By the union bound all labels are covered with probability at least $`.99`$. Sorting lower and upper endpoints separately bounds every true ordered probability simultaneously by monotonicity of order statistics. The binomial endpoints are monotone in the counts, so this can be evaluated on sorted B counts alone. This use of B ranks is confined to the simultaneous confidence test.

Every decreasing Zipf–Mandelbrot curve is log-convex in rank. It must obey $`p_5\le\sqrt{p_2p_8}`$. The B counts at ranks 2, 5 and 8 are 18250, 11692 and 5058. The simultaneous bounds give

```math
p_5> .028,\qquad
 \sqrt{p_2p_8}\le\sqrt{.04832\cdot .01382}<.026.
```

The intervals exclude every such curve. Searching over triples does not invalidate the simultaneous coverage. This rules out the specified exact independent-token account at level $`.01`$ on this vocabulary. It does not separate lexical costs from text dependence or disprove maximum entropy under different constraints. In particular the external dictionary makes the tail sensitive to domain mismatch. The head discrepancy and its finite test do not depend on an extrapolation of the tail.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
