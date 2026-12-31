# Research log for PC-7408

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The continuum construction gives stationarity and finite-volume mixing. A localized noise shift gives lower probabilities for prescribed peak patterns. Section 5 strengthens the original argument to densities in single long snapshots, arbitrary fixed prominence thresholds and a uniformly integrable tail, while keeping the order of the limits explicit.

## Verification

The signed couplings cancel in the inverse-Laplacian norm with weight −b/c. The feedback shift has bounded Cameron–Martin cost because the coupled distance decays at least linearly near the endpoint. For the many-window bound the independent densities come from separate compactly supported current shifts. Independence of the peak events is never assumed. The long-gap tail uses a count of sites and handles a possible empty snapshot at positive thresholds.

## Scope

The problem does not specify noise covariance or a peak detector. I chose independent additive white currents and a fixed smooth sampling rule, and take long time before large volume. Positive lower probabilities can be small. This does not identify a universal limiting wavelength or address vanishing noise.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007408/)

[Brauns and Marchetti](https://arxiv.org/abs/2306.08868), model and discussion of wavelength selection. [Chen #8392](https://github.com/OpenRSI-Foundation/physics-commons/issues/8392) reports numerical evidence for loss of initial dependence and finite peak-count spacing. The present argument addresses the continuum stochastic dynamics for a specified detector. [Kulik and Scheutzow, A coupling approach to Doob's theorem](https://page.math.tu-berlin.de/~scheutzow/RLM-2015-026-001-07.pdf) for convergence from equivalence of transitions. [Debussche and Zambotti](https://arxiv.org/abs/math/0601313) for background on the different scalar reflected conservative equation.

## Prior work on this problem

[Yixiong Chen #8392](https://github.com/OpenRSI-Foundation/physics-commons/issues/8392) reports finite-time simulation results. The present continuum argument proves mixing and controls rare gaps and the frequency of different spacings as length tends to infinity.
