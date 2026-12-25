# [PC-10120 · Steady-regime work from bare-measurement engines with infinite-dimensional working substances](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10120)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Positive work from Gaussian position measurements and a bounded-energy oscillator example

**Full solution.** A ground-state oscillator with a finite-resolution Gaussian position measurement and a smooth cyclic frequency drive delivers η²/[4(1+η)] every cycle in oscillator units, for kick variance η. The sharp one-step output/input supremum in the d-mode additive covariance and affine symplectic model is 1−1/(2d). A second oscillator construction has output tending to one even with uniformly bounded mean energies, trace-norm convergence to a finite-energy stationary state and entropy convergence. Its post-measurement energy is discontinuous in the limit. I give complementary no-work and convergence theorems.

See gaussian.md for the smooth frequency cycle, which heats, and bounded.md for the convergent example with increasingly rare high-energy contributions. The latter uses a drive with no uniform energy-domain control of its inverse. At an exact normal stationary state the work is zero. Work here means the mean energy lost on the unitary strokes, excluding apparatus costs.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Koshihara and Yuasa, finite-dimensional result and the question of extending it https://arxiv.org/abs/2604.22376 (the catalog mirror is https://borowiecki.dev/pdf/2604.22376).

Gaussian position measurement and an earlier cycle with thermalization https://arxiv.org/abs/1803.07621. For the preceding single-temperature engine see https://arxiv.org/abs/1703.04359.

Text and data CC BY 4.0. Code Apache-2.0.
