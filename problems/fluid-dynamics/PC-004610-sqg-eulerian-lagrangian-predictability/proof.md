# PC-4610 · Censored Eulerian passage times in two SQG ensembles

**Partial result.** These are finite-horizon averages of archived realizations. Neither a Reynolds crossover nor asymptotic scaling follows.

I restore the omitted bins and withdraw the universal speed ratio, the claimed exponent agreement, monotone steepening and the crossover extrapolation.

## Censoring

At spatial lag d use the empirical mean of $\min(T_{50},H)$ across a fixed ensemble. With c hits, mean hit time t, and n runs, the reconstructed mean is $[ct+(n-c)H]/n$. This is exactly observable under administrative censoring at H. It does not require imputing an eventual passage. Here H is the last common sampled time. Use (n,H)=(4,22) for T2_256_long and (3,10.9872) for T2_256_inv. Interpolate in log lag and difference successive means. This signed difference measures a scale trend, not a paired first-passage duration. It need not be positive in arbitrary ensembles. We show every bin, including saturation. The ratio uses the archived intrinsic Lagrangian step statistic over this Eulerian increment. Its own event selection remains unchanged.

|lag interval|long ΔE|long ratio|inv ΔE|inv ratio|
|---|---:|---:|---:|---:|
|.1024–.1448|1.13041|.295|.07465|4.490|
|.1448–.2048|.31033|1.175|.47947|.725|
|.2048–.2896|.80663|.459|.93963|.388|
|.2896–.4096|.77231|.501|.10890|3.260|
|.4096–.5793|.85654|.460|.00697|54.088|
|.5793–.8192|.67031|.635|0|undefined|
|.8192–1.1585|1.11604|.420|0|undefined|
|1.1585–1.6384|.88236|.609|0|undefined|

The former negative step resulted from differencing means on different hit sets. In the short record even the last nonzero denominator is almost exhausted. Its large ratio carries no stable physical interpretation. The output also includes both Lagrangian step series.

## Withdrawn extrapolations

For R3 and R4 the formula ζ₂/2−1 predicts −.23 and −.32, compared with −.437 and −.496. At the same .098 initial scale R5 gives −.245. The earlier proposed steepening fails this check. The sequence .0351, .0311, .0284, .0315 for the normalized Eulerian exponent also gives no support for imposing positive .20 scaling. No crossover estimate is retained.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004610/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15441#issuecomment-8231945504) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/62cb9652838b7169d02ec00dfad0d889eac34440/problems/fluid-dynamics/PC-004610-sqg-eulerian-lagrangian-predictability) · [Sources and checks](README.md)
