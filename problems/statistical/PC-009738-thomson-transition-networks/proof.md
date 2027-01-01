# PC-9738 · Degree tails in 13 sampled Thomson networks and their dependence on sampling and relaxation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result**

## 1. What the searches sampled

For charges on a unit sphere, use $E=\sum_{i<j}|\mathbf r_i-\mathbf r_j|^{-1}$. A search for a first-order saddle is followed by downhill relaxations on either side of its negative mode. The stored undirected graph collapses multiple connections to one edge per pair of distinct endpoint identifiers. This analysis inherits the original finite-precision identification of equivalent minima. The verifier checks the final edge lists for loops and repeats. Repeated searches can recover the same saddle, and several saddles can connect the same minima.

The last row of each of the 13 snapshot tables gives cumulative counts. Taken once per run, they give 179,786 searches, 176,925 convergences and 59,839 after summing each run's unique transition-state count. Overlap across runs is possible. Only the four archived examples from each run were independently checked here. Each of those 52 examples has one negative tangent Hessian mode to numerical tolerance after accounting for rotations. Five examples fail to reproduce both endpoint energies to the chosen tolerance on independent downhill replay. This introduces an edge-assignment uncertainty in addition to incomplete discovery. The numerical Hessian check is local and cannot certify a global minimum.

**Whole sampled graphs** compared with [Mehta et al., Table I](https://arxiv.org/abs/1605.08459). Each entry is vertices / distinct edges. Last addition means the difference of the final two cumulative snapshots. The benchmark is itself a sampled database, so a ratio of counts is neither an intersection fraction nor a sampling probability.

|Charges and run|Observed|Benchmark|Last addition|
|---|---:|---:|---:|
|120 L-BFGS|204 / 1201|—|8 / 89|
|120 gradient flow|202 / 1202|—|5 / 106|
|132 deep|722 / 4585|1183 / 8700|28 / 242|
|135 uniform|400 / 1546|1585 / 11285|43 / 354|
|138 uniform|937 / 4105|3226 / 20150|77 / 535|
|144 uniform|865 / 3911|4534 / 33113|78 / 569|
|150 uniform|2040 / 7238|9774 / 87203|252 / 1905|

The other six runs and ratios are in the first block of verification_output.txt. At 150 the count ratios are 20.87% and 8.30%. Tail analysis uses the **largest connected component**, which there contains 2003 vertices and 7226 edges. The distinction matters because adding edges can move previously observed vertices into the tail, while new low-degree vertices can change its normalization.

## 2. Tail diagnostic and results

Let $k$ be the number of distinct neighbours. The statistic tested is the discrete probability mass $p(k)=k^{-\alpha}/\zeta(\alpha,k_{\min})$ above a data-selected threshold. Use likelihood for the exponent and minimize a discrete Kolmogorov–Smirnov distance over candidate thresholds retaining at least 50 observations (30 in components below 250 vertices). For a semiparametric bootstrap, resample the empirical body and generate the fitted tail with its observed mixing weight, re-estimating the threshold and exponent on each trial. The fast replay uses a reduced threshold search in bootstrap trials. The comparison with a lognormal and with $k^{-\alpha}\exp(-\lambda k)$ uses the same observed tail. Write $R$ for the sum of log likelihoods of the pure law minus the alternative. The cutoff model has $\lambda\ge0$ and the pure law is on its boundary. The code uses a one-sided boundary likelihood test. These are approximate diagnostics because degrees are dependent, the threshold is fitted, sampling is selective and an infinite-support model ignores a graph's hard degree bound.

Final results from the current 1000-draw replay follow. The degree interval runs from the selected lower threshold to the observed maximum. Values of $p$ are bootstrap goodness-of-fit diagnostics for the pure law. Use 0.10 as a descriptive screen.

|Sample|Degree interval|Tail vertices|Exponent|$p$|Lognormal comparison $p$|
|---|---|---:|---:|---:|---:|
|120 L-BFGS|5–109|137|2.08|0.027|0.077|
|120 gradient flow|5–107|146|2.12|0.257|0.090|
|132 deep|11–497|182|2.32|0.806|0.993|
|135 uniform|5–259|192|2.49|0.437|0.239|
|138 uniform|6–765|394|2.52|0.575|0.437|
|144 uniform|12–473|105|2.25|0.889|0.973|
|150 uniform|4–491|973|2.26|0.081|0.743|

Low-energy hubs coexist with this ambiguity. For instance, at 132 deep the lowest-energy vertex has 497 neighbours and the energy-degree rank correlation is −0.633. Yet the lognormal likelihood difference is essentially zero. The other protocols at 132 and 138 also fail to separate those two families. A high goodness-of-fit probability supplies no preference between them.

At 120 the original 2500-draw analysis gave 0.030 for L-BFGS and 0.246 for gradient flow. The new run changes the number of draws and the resampling streams. Both analyses give **different decisions between the two relaxations**. Separately, the cutoff comparison favours a cutoff under both protocols, $R=-4.18$ and $-4.09$ with approximate boundary probabilities 0.00191 and 0.00212. Absolute compatibility and relative fit ask different questions. A competing fit can improve the likelihood even when an absolute test fails to reject.

## 3. What growing the graph shows

The earlier growth analysis of the 120 L-BFGS sample went from 147 component vertices and a bootstrap probability 0.330 to 204 and 0.030. At 150 the original final value was 0.085, near the screening threshold. The present replay refits the final graphs and audits snapshot counts. It does not recreate every earlier random search. At 150 the final cutoff comparison at the selected threshold gives $R=-0.80$ and $p=0.103$, while the lognormal comparison gives $R=-0.15$. There is no robust selection of a unique tail. Growth is still substantial even in the smaller cases. Neither full-network scale freedom nor its negation follows from these samples.

## Sources

[Thomson networks](https://arxiv.org/abs/1605.08459), [tail analysis of energy landscapes](https://arxiv.org/abs/1709.02046), and [discrete tail fitting](https://arxiv.org/abs/0706.1062).
