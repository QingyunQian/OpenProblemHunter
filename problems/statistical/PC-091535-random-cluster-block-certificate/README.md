# PC-91535 · Strict pair correlation through rank seven or nullity five, with an exact block criterion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do two pairwise connectivity events have nonnegative covariance in the random-cluster model below cluster weight one?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091535/)

**Partial result**

For every $0<q<1$ the covariance is nonnegative if each biconnected block individually has rank at most 7, nullity at most 5, or at most 14 edges. For feasible pairs in this class it is positive exactly when the two routes in the block tree traverse a common block (counting bridges). At fixed q even the unnormalized determinant has nonnegative coefficients in the edge activities.

The finite step uses a graph generator and exact integers. It gives no sign test for all larger irreducible blocks. The previous reported unconditional thresholds were 5, 3 and 9 respectively.

## Reproduction

Use C++17 and `geng` from [nauty 2.8.9](https://pallini.di.uniroma1.it/). In `submission/` run `GENG=/absolute/path/to/geng sh run.sh`. The temporary input holds graph6 lines. Each row reports input size, retained graphs, tested unordered event pairs, cases with negative raw polynomial coefficients, and zero values at one. The run must finish all ten rows with exit code zero.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091535/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15307)

[Çiçeksiz and Ravichandran](https://arxiv.org/abs/2610.00549) · [Earlier finite cases and reductions, #351913](https://github.com/lefttosolve2/open-math-agents/pull/351913) · [Pivotal support work, #410605](https://github.com/lefttosolve2/open-math-agents/pull/410605) · [McKay and Piperno, graph generator and citation information](https://pallini.di.uniroma1.it/)
