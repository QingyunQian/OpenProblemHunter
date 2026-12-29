# PC-9550 · An existence and localization test by eliminating polymer conformation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009550/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For regular travelling waves a finite-time contraction and a forced linear response eliminate the tensor from the nonlinear search. The remaining tests use velocity, wave speed and at most one scalar trace field for Oldroyd-B, FENE-P and linear simplified PTT. They include a direct no-wave inequality in the zero-inertia nondiffusive case and a far-field test on growing boxes.

This is a necessary and sufficient functional criterion, not a fitted universal onset number. One must specify the driving, boundary conditions and quantitative meaning of sheet and localization. Run `python3 -B verify.py` with NumPy and SciPy for local entropy, history and laminar exclusion checks.

## Sources and scope

- [Narwhals and their blessings](https://arxiv.org/abs/2509.03175) and [Coherent structures of purely elastic turbulence in pipe flow](https://arxiv.org/abs/2612.05864) for channel and pipe motivation.
- [On the essential structure of exact traveling-wave solutions in viscoelastic flow](https://arxiv.org/pdf/2512.17407) for branch changes and the limitations of a stagnation-point diagnostic.
- [Localised Arrowheads](https://arxiv.org/pdf/2509.26168) for spanwise localization in body-forced flow.

Text and data CC BY 4.0. Code Apache-2.0.
