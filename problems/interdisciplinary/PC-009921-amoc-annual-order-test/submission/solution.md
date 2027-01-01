# PC-9921 · A one-state ordering test on the CESM overturning branches and a cubic forecast test on the ramp

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Early-warning skill of a noise-driven tipping-hysteresis surrogate calibrated to an Earth system model](https://openrsi.foundation/openrsi-physics/commons/p/PC-009921/)

**Partial result**

At 0.465 Sv of held freshwater forcing the CESM annual transport record gives log e-value 17.25 against all time-homogeneous one-state models with nondecreasing one-year threshold forecasts, including directly observed scalar white-noise cubic diffusions. The pre-collapse hosing ramp gives 40.93 against an unrestricted Gaussian cubic one-step response with linear forcing. The tests give the null the best fit even on the scored data.

This is a direct annual-state falsification test on published hosing experiments. Annual averages can themselves hide state. The result leaves latent annual averaging, colored noise, warming-driven generalization and comparative alarm lead times open. These statistics test the stochastic surrogate law rather than the CESM equations or the existence of a fold.

## What can be tested without choosing fold locations?

I use the annual AMOC transport variable from the CESM experiments of van Westen, Vanderborght and Dijkstra. The direct-state assumption identifies the reported annual value with the state at an annual sampling time, with an arbitrary fixed affine change of units. The control is freshwater forcing. This is a concrete precursor time-series test in the hosing experiment. It does not equate freshwater forcing with global temperature.

**Order test.** At constant forcing consider a scalar Markov process with a time-homogeneous transition at the annual step, for which the probability
$$p_b(x)=P(X_{t+1}>b\mid\mathcal F_t),\qquad x=X_t,$$
is nondecreasing in $x$ for each $b$, where $\mathcal F_t$ is the complete observed history. This is required by a scalar autonomous cubic with additive white noise. Couple two initial conditions with the same future Brownian path. For drift $f$, the difference obeys $d(X'-X)/dt=f(X')-f(X)$ with the common noise canceled. On any finite interval of existence this is a linear equation in the difference with the continuous divided difference of the cubic as coefficient. The initial order is preserved, so the larger initial condition has at least as large an exceedance probability. A negative affine scale also preserves stochastic ordering after reversing both input and output order. This restriction does not assume stationarity of the initial law, a Gaussian annual transition, a particular inertia, or proximity to an equilibrium. A forced branch relaxing from an atypical initial value is allowed. The scalar law and its noise statistics must be fixed on the branch.

**Annual cubic test.** Also consider the discrete surrogate
$$
 X_{t+1}=b_0+b_1 X_t+b_2 X_t^2+b_3X_t^3+b_4 F_t+\sigma Z_{t+1},
$$
with $Z_{t+1}$ conditionally standard normal independent of past observations and $\sigma>0$ fixed. The forcing $F_t$ is constant within a held branch and affine in year on the ramp segment. This contains explicit annual Euler steps with additive Gaussian fluctuations and affine control coupling, with even the restrictions relating the fold locations removed. This null need not preserve order. Conversely the order null need not have Gaussian conditional laws. Failure of this recurrence alone could reflect time discretization.

## A predictable likelihood comparison

Reserve the first third, rounded down, for initial fitting. Standardize by that prefix's mean and population standard deviation. No future values are used to transform the series. At each scored time let $Q_t$ be a predictive density or a Bernoulli law calculated from the past, and let $P_{\theta,t}$ denote the null conditional law of the same next observation $Y_{t+1}$, either the real value or its threshold bit. Use
$$
 E=\frac{\prod_t Q_t(Y_{t+1})}{\sup_{\theta}\prod_t P_{\theta,t}(Y_{t+1})}.
$$
For a true fixed parameter or true probability function, the denominator dominates its likelihood path by path. The product using that true likelihood in the denominator has conditional expectation at most one by successive conditioning. This includes the binary case with $p=0,1$, since missing support only decreases the expectation. The past can include full real observations even when scoring bits. Thus $E$ has null mean at most one, also conditional on the prefix, and $P(E\ge1/\alpha)\le\alpha$. An arithmetic mean of such ratios remains valid without independence. Report natural logs **after** averaging. These are finite-sample statements for specified stochastic nulls, not asymptotic fits of the sampling distribution of CESM.

For the annual cubic denominator, least squares on all scored transitions followed by the maximum-likelihood variance gives the supremum. With $m$ transitions and residual sum of squares $S$ its log is $-m(1+\log(2\pi S/m))/2$. For each threshold, fit even an arbitrary nondecreasing probability by sorting current values, pooling ties, and merging adjacent groups whenever their success proportions decrease. The terminal groups give the Bernoulli maximum. To see this, within a pooled group every prefix has proportion at least the group proportion, by induction on merging a higher-mean left group and a lower-mean right group. At a final group with fitted probability $p$ in the open interval the directional log-likelihood derivative toward any monotone candidate $v$ is
$$
 \sum_{i\text{ in group}}(y_i-p)(v_i-p)/(p(1-p)).
$$
After combining ties by multiplicity, summation by parts makes this nonpositive because the residual prefix sums are nonnegative and the group sum is zero. All-zero and all-one groups already attain the maximum on their own. Concavity proves the assertion. Sorting uses future observations only on the null side, as allowed by the pointwise domination argument.

## Data and predictable forecasts

Each branch name gives its starting year on the quasi-equilibrium run. The 0600, 1500 and 1550 held-flux experiments correspond to 0.18, 0.45 and 0.465 Sv, respectively. They remain on the overturning branch, although they adjust for centuries. Higher-flux branches can collapse. For the three lower forcings take the first 500 records after skipping the two leading entries including the branch year. In each of the three higher cases take only the first 100 after this skip for a common short comparison. These windows are not defined by retrospective threshold crossings. On the ramp use years 1–1700 of the QE file, ending before the published collapse. Years in distinct files refer to separate continuations of model time. No likelihood is multiplied across these runs.

At each forecast time use the following fixed recipe.

* Fit autoregressions with $d=1,2,5,10,20$ lags separately. For each $d$, use all available earlier rows with a complete lag vector $x_i$ including an intercept. With past target values $z_i$, set $A=\operatorname{diag}(0.01,3,\ldots,3)+\sum x_ix_i^T$, $v=\sum x_i z_i$ and $\hat b=A^{-1}v$.
* Give the next observation a normal density with mean $x_{\rm next}^T\hat b$ and variance $\max(0.01,(2+\sum z_i^2-v^T\hat b)/(2+\#\text{rows}))$. Score before updating. For the cubic comparison average the five resulting likelihood ratios equally.
* At constant forcing also score exceedance of the 25th, 50th and 75th percentiles of the initial prefix (NumPy linear interpolation). Convert the predictive normal to its exceedance probability clipped to $[10^{-8},1-10^{-8}]$. Compute a separate order-constrained maximum for each threshold. Average all fifteen ratios with equal weights. This does not estimate any threshold from the scored period.

## Results

| File | Scored model years | Count | Annual cubic log E | Order log E |
|---|---|---:|---:|---:|
| 0600 | 767–1100 | 334 | 6.066 | −0.947 |
| 1500 | 1667–2000 | 334 | 10.945 | 1.526 |
| 1550 | 1717–2050 | 334 | 41.464 | 17.250 |
| 1600 | 1634–1700 | 67 | −8.760 | −1.762 |
| 1650 | 1684–1750 | 67 | −6.134 | −3.303 |
| 1700 | 1734–1800 | 67 | −4.429 | −2.601 |
| QE | 567–1700 | 1134 | 40.932 | — |

For these 13 specified comparisons a Bonferroni threshold for family error at most 0.05 is $\log(13/0.05)$. The 1550 branch exceeds it under both nulls. Even giving each null its own best fit on the scored sample cannot account for this predictive advantage at conventional test levels. In the order test on that branch the principal contributions come from the upper quartile threshold with ten and twenty lags (individual log ratios 19.81 and 18.00). The one-lag predictor has negative log ratios for all three thresholds. The three short branches give no rejections. Low scores do not validate a model, particularly with 67 observations. The family calculation covers the stated tests for fixed windows and does not account for prior selection of a published simulation because of its behavior.

The ramp provides a separate illustration. The Gaussian cubic fit leaves a sample lag-one residual correlation of only −0.00784, yet lag lengths 10 and 20 give log ratios 41.93 and 41.76. A check limited to lag one would miss this failure of conditional prediction. The order statistic is omitted on the ramp, since the transition law there need not be time homogeneous.

## Boundaries of this negative result

This rules against the **direct annual-state** interpretation in the stated experiments. At 0.465 Sv the restriction is a consequence of scalar order preservation and a fixed Markov transition, so tuning the cubic equilibria, inertia or white-noise strength cannot remove it. The test includes branch adjustment. It should not be interpreted as a result for the equilibrium tail alone. There is no claim that a failure of this kind is unique to an approaching bifurcation. The recurrence is rejected even on the 0600 branch.

An annual transport reported by an earth system model can be an average over an evolving latent state. Even if the latent state were a scalar Markov diffusion, a sequence of such averages need not be Markov. Colored forcing, changing noise statistics and additional circulation variables likewise fall outside the order null. A forecast of annual variability also differs from a forecast of collapse time. There is no test here of which alarm has smaller false-positive or missed-alarm rates on independent warming ensembles.

### Reproduction

From the pinned data tree below, for each label $j$ in 0600, 1500, 1550, 1600, 1650, 1700 save the file `CESM_<j>/Ocean/AMOC_transport_depth_0-1000m_branch_QE.nc` as `<j>.nc`. Save `CESM_QE/Ocean/AMOC_transport_depth_0-1000m.nc` as `QE.nc`. Run `python3 annual.py` in the same directory using [this script](../annual.py). [Output and input file digests](../check_output.txt) include individual scores. The script checks time spacing, full rank and agreement of the fitted binary log likelihood with a second implementation that repeatedly takes the longest prefix having minimal average. Indeed the prefix property above and increasing fitted means make the first terminal group, including any equal-mean neighbors, precisely this longest prefix. Then repeat on its complement.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009921/)

- [Huntingford, Ritchie and Clarke](https://npg.copernicus.org/articles/33/385/2026/) for the surrogate and [van Westen, Vanderborght and Dijkstra](https://esd.copernicus.org/articles/16/2063/2025/) for the constant freshwater branches, the quasi-equilibrium experiment and the transition.
- [Archived model output](https://github.com/RenevanWesten/AMOC-Saddle-Node/tree/e063b6ea64edbab18e2c36a8f22eb5309d6b88c0/Data) and the corresponding [analysis code](https://github.com/RenevanWesten/AMOC-Saddle-Node/tree/e063b6ea64edbab18e2c36a8f22eb5309d6b88c0/Program). [Zhang et al.](https://arxiv.org/abs/2509.06450) for a different AMOC warning strategy.
- [Wasserman, Ramdas and Balakrishnan, Universal inference](https://arxiv.org/abs/1912.11436) for likelihood comparisons. The conditional argument and order-constrained maximization are given here.

## Prior work on this problem

The posing study develops the deterministic cubic. The CESM branch study provides annual transport data and stability evidence. The new comparison uses a conditional likelihood bound for all monotone one-step probabilities and a separate assessment of Gaussian cubic regressions on the same records. I found no prior Physics Commons solution on the card.
