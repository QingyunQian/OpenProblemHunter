# PC-5433 · Crystal compatibility at both sizes and a controlled reversal by sampling history

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5433) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

I enumerate every embedded Bravais crystal for two cell shapes, prove a lower bound on its low-temperature weight relative to regular patches, and exhibit finite-time sampling dependence at fixed final temperature. For N=504, 654 of 1560 rhombus lattices are stealthy. The same jittered seed gives peak fractions 0.055 or 0.974 under two schedules.

Addresses the sampling-protocol alternative and the compatibility and size dependence. The exact rank calculation gives relative weight lower bounds T^(−21/4) and T^(−89/4) against fixed regular patches in the two rhombi.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy. [Full ranks and trajectories](trace/check.txt).

The finite-time result concerns the specified Metropolis experiments, not an equilibrium phase diagram, a replay of Fig. 13 MD or a total equilibrium basin probability.

## Sources

[Zhang, Stillinger and Torquato, Fig. 13 and Appendix A](https://arxiv.org/abs/1508.04749), [stacked sliders](https://arxiv.org/abs/1508.04728).
