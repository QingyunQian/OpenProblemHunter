# PC-5693 · Temperature deletion and split-run sensitivity of molecular glass fragility estimates

**Partial result.** I withdraw the causal theorem, universal ordering and quantitative pressure amplification law. The result is a sensitivity analysis of existing trajectories with no equilibrium or infinite-size inference.

The reviewer identified reversals, short low-temperature runs and size dependence. The analysis now screens raw trajectories before pooling and reports missing estimates along with deletion ranges.

## A narrower comparison

Use [the original run table](data/all_simulations.csv). At each tag and temperature discard rows whose two half estimates are nonpositive or differ by a factor above 1.5. Require at least 20 measured relaxation times in production for the observable under study. The half-run check is a common diagnostic, not an independent equilibration test of every observable. Also remove the two flagged cold poly_wca_P30 points. On cooling from 0.95 to 0.91, the atomic time fell from 364.48 to 265.79 with half ratios 2.95 and 2.01. Screening is retrospective and can itself favor shorter times.

Use the geometric mean of accepted times at each target temperature and the mean measured T. Reject nonmonotone series and require at least six temperatures. With \(x=1/T\), estimate \(\log \tau_\infty,E_\infty\) as intercept and slope on the four hottest points. Set \(l=\log_{10}(\tau/\tau_\infty)\). Interpolate x at \(l=2.5\), fit a quadratic q to natural log time versus x for \(l\ge1\), and report \(xq'(x)/\log(10)\) there. Also interpolate \(Y=T\log(\tau/\tau_\infty)/E_\infty\) against l. Report missing when coverage fails.

Recompute including the hot fit after deleting each temperature in turn. [The output](audit.txt) gives the full screened estimate, the envelope over it and all finite deletions, and the number available including the full fit. For sbb_tri_P30 atomic times, \(m_{2.5}=5.807\) with envelope [5.710,5.864] and \(Y=1.523\) [1.518,1.569], 12 of 13 fits. At V116 the corresponding values are 4.221 [4.186,4.356] and 1.229 [1.229,1.279], 11 of 12 fits. This contrast survives the available deletions. One deletion in each loses the target. The envelopes measure sensitivity to observed temperatures, not statistical confidence intervals. Single runs cannot supply independent trajectory errors. No nonzero physical effect is inferred from these ranges.

## What the checks invalidate

* At 1.32 the two M=200 atomic times 10.82 and 9.09 compare with 6.66 at M=500. One M=200 run fails the screen. Density agreement cannot bound this size dependence.
* The filtered point-particle poly_wca_P30 and bent_k15 center-of-mass curves do not yield m2.5. In the old analysis the former exceeded the molecular estimates and the latter depended strongly on retention of cold points. On atomic times the unscreened poly baseline exceeded tri_h300, and its normalized barrier could exceed both rigid and sbb trimers. Dimer separation and stiffness likewise did not give the proposed monotonicity. I retain no such trend.
* For the sbb center of mass the earlier amplification estimate 2.03 versus 1.54 already misses by about 32% of the observation. The retained atomic contrast does not validate this estimate or isolate translation–rotation coupling.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005693/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14385#issuecomment-8212574490) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e5abb829cd5041df2c894409a6e5c91e2c3fcb2a/problems/statistical/PC-005693-molecular-glass-rt-fragility) · [Sources and checks](README.md)
