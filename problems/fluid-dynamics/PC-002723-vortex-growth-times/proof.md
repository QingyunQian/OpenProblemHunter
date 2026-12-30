# PC-2723 · Lattice-onset and threshold clocks in finite active vortex ensembles

**Partial result.** Three close drives in one box do not determine a nucleation exponent. I withdraw the general no-improvement conclusion and any identification of t40 with lattice nucleation.

The reviewer pointed out that t40 probes an early plateau. The new analysis compares four thresholds with a persistent structural clock, using the same time interval and both paired and independent seed resampling.

## Operational definition

For side \(13\pi,\ b=0.01,\lambda=7\), use ten runs at each of 0.76, 0.79 and 0.82. On the quarter-unit output mesh identify the start of the first 80 consecutive samples with at least ten selected cores, polarity fraction at least 0.95 and sixfold order at least 0.60. This probes an ordered episode, without assuming that it is irreversible. All 30 runs have such a start. The medians are 132.75, 184 and 151.25. The early t40 values of the ensemble means are only 16.25, 16.11 and 18.29. Normalization uses the final 200 output samples of each ensemble mean.

## Clock comparison

For each scale vector s, evaluate the three normalized ensemble curves at \(t s_i/\bar s\) by linear interpolation for t from 0 to 228 with step 0.25. Take the square root of the time mean of the population variance across drives. Equal s give 0.03246. First passages of the ensemble means at fractions 0.4, 0.6, 0.8 and 0.9 give 0.03799, 0.04088, 0.03026 and 0.04751. Persistent median starts give 0.03532. Thus the direction of change depends on the clock.

Resample whole runs 2000 times. With a shared index draw across drives the 10th and 90th percentiles of the change in RMS from common to structural are −0.01736 and 0.01236. With independent draws they are −0.02104 and 0.01455. The slope of log median time against log drive is 1.76, with ranges [−0.35,6.08] and [−1.60,7.10] respectively. The ranges are descriptive, conditional on these drives and initialization. Neither a unique slope nor a superior clock follows.

### Computation and resolution

A solenoidal real Fourier field with independent Gaussian stream-function coefficients for one of each conjugate pair at \(0<|k|\le1.5\) starts each member. Normalize the initial rms speed to .01. The code evaluates the velocity nonlinearity in rotational form \(\lambda\omega(u_y,-u_x)-b|u|^2u\), applies the orthogonal incompressibility projector and evolves the spatial mean too. It keeps the strict disk of radius \(N/4\) in integer modes for cubic dealiasing on \(N^2\) grid points. It integrates \(a-(1-k^2)^2\) exactly using an integrating factor with three-step Adams–Bashforth on the transformed nonlinear term, starting with repeated nonlinear history. The zero-horizontal-frequency conjugates are enforced explicitly. The production runs used \(N=64,\ \Delta t=.005\).

Two seeds per primary drive were repeated at \(N=80,\ \Delta t=.0025\). For these matched subsets the late enstrophies at the two resolutions are (6.272, 6.285), (6.745, 6.749), (7.054, 7.038) and late \(Q_6\)'s agree to .005. First crossings are appreciably less stable. The \(t_{40}\)'s change from 15.46, 24.15, 21.55 to 20.44, 14.86, 13.35. These two-seed checks establish the late regime much better than the precision of an onset exponent. They are a reason to avoid interpreting a small positive or negative fitted power as universal.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002723/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14095#issuecomment-8209451734) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/843c6d0718325fcc59819ea7c20af3473c62b507/problems/fluid-dynamics/PC-002723-vortex-growth-times) · [Sources and checks](README.md)
