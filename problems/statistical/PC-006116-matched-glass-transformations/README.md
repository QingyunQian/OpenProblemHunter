# PC-6116 · Paired melting times for continuous diameter relaxation and fixed-histogram swaps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006116/) · [Solution](proof.md) · [Verifier](verify.py) · [Output](check.txt) · [Public research log](log.md)

In a 2D polydisperse soft-disk glass at fixed area fraction and proposal counts, continuous diameter relaxation increases the mean overlap half-time by 204 sweeps for local energy optimization and 76 sweeps for long-wave optimization (64 independent matched preparations at N = 64). Both gains accompany changes in the size distribution. Switching to long-wave optimization lowers the low-mode power yet shortens the mean half-time under each diameter rule. A larger system and a hotter reheat test which contrasts persist.

## Reproduction

Run `python3 -IB verify.py` with NumPy to check all 464 records and compute paired intervals. Use `python3 -IB verify.py --full` with g++ on Linux to regenerate and compare every row. Floating-point differences can redirect long trajectories. [Source](disks.cpp) · [Main](main.dat) · [Higher temperature](hot.dat) · [Larger system](big.dat). Each row contains seed, objective (0 local), rule (0 swap), accepted size moves, energy per disk, B, local and global order, mean diameter, CV, mean squared diameter, six bin counts, three crossing times, overlap integral by right sums, end overlap, energy per disk and global order after heating, and late half-time. A time one sweep above its observation window codes censoring.

## Sources and scope

[Leoni et al., Computational Methods toward Ultrastable Glasses](https://arxiv.org/abs/2605.02679) · [Galliano and Berthier, Identifying the relevant parameters in design strategies for stable glasses](https://arxiv.org/abs/2605.12127)

Numerical answer for the specified finite model. Time is measured by a displacement-only Monte Carlo overlap clock. The diameter move sets have equal attempted budgets and unequal acceptance. No thermodynamic glass transition or large-system limit is inferred.

Text and original data CC BY 4.0. Code Apache-2.0.
