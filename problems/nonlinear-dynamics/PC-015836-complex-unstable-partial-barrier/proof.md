# PC-15836 · Unfiltered recrossing counts for Birkhoff-filtered exit surfaces

**Partial result.** These finite-orbit results do not quantify a Liouville flux, establish an impermeable KAM curtain or construct a three-dimensional cantorus belt.

I withdraw Eq. (19), the Liouville column and all corresponding enhancement factors. This full scan replaces the earlier Tables and checks. The old forward-exit statistic cannot supply a backward survival correction.

## A pathwise identity

For the original map with the other two couplings both 0.1, use the fitted coordinate and the filtered time series of Check 6. At each threshold c let $b_t=1$ if the coordinate is strictly below c and zero otherwise. On a finite record
$$
\sum_t b_t(1-b_{t+1})-\sum_t(1-b_t)b_{t+1}=b_0-b_T.
$$
Summation over the exit records gives $N_{\rm out}-N_{\rm in}=N_{\rm start}$ for the terminal convention here. The driver checks this before division at every parameter, filter and threshold index and requires a positive denominator. Thus $J_{\rm out}/\gamma=1+N_{\rm in}/N_{\rm start}$ in the count normalization. An excess is a direct count statistic. A minimum chosen on this ensemble has no out-of-sample optimality guarantee.

## Complete minima

Use the previous training and evaluation generators with one thread. Retain all 29 equispaced thresholds between the original fitted-coordinate percentiles 35 and 95, including both endpoints. No committor or 95% start filter is applied. Each cell lists the minimum and its zero-based threshold index.

|filter K|0.2870|0.2880|
|---:|---:|---:|
|64|5.64775 (21)|33.34667 (23)|
|256|1.65943 (24)|5.34333 (21)|
|1024|1.33055 (25)|2.30000 (28)|
|2048|1.22538 (21)|1.72667 (28)|

The endpoint minimizers at 0.2880 illustrate the risk in interpreting a grid minimum as a physical dividing surface. The output columns give K₁, K, index, c, starts, outward, inward and raw ratio.

## Scope of reversibility

With the source and exit labeling of the review, the backward probability at x involves $1-q^+(Sx)$ for the reversor S. A forward exit fraction evaluated on the outgoing ensemble at x cannot replace it without a separate invariance argument about the reflected ensemble. No such argument is available here. Similarly, finite regularity samples on an approximate energy section cannot determine connectivity. The curtain and belt pictures remain hypotheses.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015836/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13814#issuecomment-8231596814) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/688d4002fa3f01e9c1cad3fa2f90175733782a68/problems/nonlinear-dynamics/PC-015836-complex-unstable-partial-barrier) · [Sources and checks](README.md)
