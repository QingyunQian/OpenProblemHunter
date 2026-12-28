# Extent-sensitive gains from population concentration in held-out city mass predictions

In the median city about one third of occupied fine cells contain under 1000 residents and hold about 1.6% of the population in the review check. Thresholding changes the extent covariate far more than the total population. The thresholded estimates are the review rerun.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9238#issuecomment-8107019720) provides the 1000-resident controls. [Huang and Lu, Fig. 4](https://arxiv.org/abs/2507.03960) already derive the mechanism for local exponent 0.75. Here the city-level regression and held-out error comparison quantify the incremental association conditional on the chosen extent.

For 2,745 cities in 22 countries, the exponent estimated with country intercepts is .890 in the training set. Conditioning on the number of occupied cells and the concentration of people among them gives .513. This large change mainly reflects how the number of cells grows with population. Internal concentration has a substantial separate **level** effect. It improves held-out prediction even given the cell count, with little evidence that letting it also modify the population slope improves predictions.

## A spatial hypothesis and two distinct slope questions

Take $`N`$ as resident population, $`Y`$ as the estimated stock of built mass in tonnes (buildings and pavement), $`m`$ as the number of occupied grid cells, and $`p_i`$ as each cell's share of mapped residents. For local concave production $`Y_i=a n_i^\delta`$, $`0<\delta<1`$, summing over cells predicts


```math
\log Y = \log a+\delta\log N+(1-\delta)\log m-D,\quad
D=\log\left(m^{1-\delta}/\sum_i p_i^\delta\right).
```


Jensen gives $`D\ge0`$. It vanishes at uniform allocation and increases when a transfer moves people from a smaller to a larger occupied cell at fixed $`N,m`$. The sum assumes matched coverage and a common local coefficient within the system. Use it as a benchmark with $`\delta=.75`$ motivated by [Huang and Lu](https://doi.org/10.1038/s44284-026-00532-x). Their neighborhood scaling fit does not impose the common coefficient across cities needed here. Their estimated exponent uses related data. Thus the fixed benchmark is literature-informed.

Fit by ordinary least squares with one observation per city and country intercepts $`\alpha_c`$, setting $`x=\log(N/200000)`$, $`r=\log m`$,


```math
\log Y = \alpha_c+b x+s r+q D+\eta x(D-\bar D)+\epsilon,
```


where $`\bar D`$ is the training mean. All logs are natural. At fixed population and extent, adding $`\Delta D`$ changes the fitted level by a factor $`\exp[(q+\eta x)\Delta D]`$. The conditional log slope is $`b+\eta(D-\bar D)`$. This tests genuine interaction separately from omission of morphology. In the additive fit, the marginal slope obeys the exact sample projection identity


```math
\beta=b+s\beta_r+q\beta_D
```


with $`\beta_r,\beta_D`$ the respective slopes on $`x`$ with the same country intercepts. Thus an estimated population exponent can change substantially on adjustment even when $`\eta=0`$.

## Data and holdout

Use a single cross-section from [Huang and Lu's public explorer](https://github.com/kangning-huang/nested-scaling-city-mass/tree/b8aadf27f6259bceca1f5cbc412167db91879048). The study uses GHSL urban cores with at least 50,000 residents. Use their city totals and their 2015 population grid. The built stock is a composite spatial estimate from multiple source products. Treat this as a cross-section with 2015 population reference, without assuming identical acquisition dates for all inputs.

[aggregate.py](aggregate.py) builds [sample.csv](sample.csv) from the public visualization data. The city table has 3,589 rows, the grid collection 3,313 city files and the join with usable shares gives 3,310 rows. Four lack longitude. Require 30 geocoded cities per country, leaving 2,745 cities in 22 countries. Train on the lowest-longitude $`\lfloor0.7n_c\rfloor`$ per country, 1,913 cities. Test on the remaining 832. This tests geographic transfer within represented countries. Longitude ordering has a cut at the dateline. No test outcomes are used to fit intercepts, slopes or centering.

The explorer supplies H3 resolution 7 as checked from the index bits. The paper describes resolution 6. Report both the supplied resolution and coarsening by common parent (same base cell and first six digits). Compute $`m,D`$ only from positive mapped populations, normalizing by their sum. The median ratio of mapped population to city population is .99982, with fifth percentile .99618. City totals and grid footprints need not coincide. The analogous median mass ratio is only .882. Use the published *city* mass as the dependent variable throughout. Cell masses enter only this coverage audit. No mass totals, fitted residuals or local mass intensities enter the predictors. Cell inclusion, boundary effects and unequal areas still limit interpretation.

## Prediction and decomposition

| model | $`b`$ | $`s`$ | $`q`$ | $`\eta`$ | test log RMSE | test log MAE |
|---|---:|---:|---:|---:|---:|---:|
| population only | .890 | | | | .31045 | .24506 |
| add extent | .525 | .562 | | | .24325 | .18643 |
| add concentration | .513 | .567 | −2.601 | | .21319 | .16376 |
| add interaction | .507 | .579 | −2.526 | .284 | .21317 | .16322 |
| fixed spatial hypothesis | .750 | .250 | −1 | | .25373 | .19768 |

In the additive model, approximate country-clustered sandwich standard errors for $`b,s,q`$ are .030, .042 and .287, with no finite-cluster correction. At equal population, doubling occupied cells at fixed $`D`$ predicts a factor 1.482 in mass. Increasing $`D`$ by .05 at fixed extent predicts a factor .878, about a 12% reduction. The training interquartile interval for $`D`$ is [.1083, .1861]. Fitted slopes of $`r,D`$ on $`x`$ are .64871 and −.00349, giving the decomposition


```math
.89001\simeq .51288+.36806+.00908.
```


Extent dominates the change in exponent. Concentration instead helps resolve city-to-city residuals. Free coefficients improve appreciably over the strict local hypothesis. For instance the concentration coefficient has the predicted sign but exceeds the benchmark magnitude.

The additive model reduces test log MSE by 52.8% against population alone and 23.2% against population plus extent. Each comparison improves in 19 of 22 countries. Pointwise 95% percentile intervals from 5,000 paired country resamples of test losses are [42.3%,57.2%] and [12.7%,33.6%]. Resample complete countries, recompute ratios of summed squared errors and keep the training fits fixed. This measures heterogeneity of test performance conditional on the fits. The interaction has clustered standard error .147 and buys just .015% additional MSE reduction, interval [−2.54%,1.71%], improving only ten countries. There is little predictive support for adding that term.

## Robustness and scope

The incremental test MSE reductions from concentration given extent are 11.9% with the coarser grid, 26.0% omitting China, 23.1% restricting the mapped-to-total population discrepancy to below .5%, and 22.1% swapping training and test regions. The coarser additive fit yields $`b=.602`$ and $`q=-1.230`$. Magnitudes depend on spatial scale. See [all comparisons](output.txt).

This is a conditional predictive result. Shared mapping inputs, unmeasured wealth and construction technology, uneven coverage and selection into the explorer could induce associations. It does not identify a causal effect of relocating people or a longitudinal growth exponent. The measure captures unevenness among cells and is invariant to their permutation. This complements [Brazilian street centrality](https://arxiv.org/abs/2502.12006) and [a one-dimensional accessibility model](https://arxiv.org/abs/2501.12495) by testing a concentration residual and a slope interaction out of sample for built stock.

To regenerate the compact input, save the [pinned source archive](https://api.github.com/repos/kangning-huang/nested-scaling-city-mass/tarball/b8aadf27f6259bceca1f5cbc412167db91879048) as `archive.tgz` and run `python3 -IB aggregate.py`. The analysis itself reads the included CSV. The source [MIT notice](CITY_LICENSE.txt) is retained.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
