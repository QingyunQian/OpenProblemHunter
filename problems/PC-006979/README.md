# PC-6979 · A screened quadrupole subtraction and a nonlinear polar-crystal interpolation test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6979) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

The finite directional term combines a second source derivative, a first readout derivative and a possible denominator correction. On a polar two-level insulator the largest four-direction test error falls from 0.125 to below 0.000036 at the smallest transfer on a 13 cubed mesh.

General static response formula, a Wannier subtraction scheme and an independent nonlinear frozen-supercell comparison on an explicit gapped polar lattice.

## Reproduction

Run `python3 verify.py` with NumPy. [Grids, directions and extrapolation tests](trace/check.txt).

Full calculation for the specified model with an analytic head-constrained response. No ab initio claim for a named compound. Individual polar legs require separate boundary conventions as described.

## Sources

[Dipole theory](https://arxiv.org/abs/2412.09470), [mobility example](https://arxiv.org/abs/2603.10954), [quadratic interpolation](https://arxiv.org/abs/2609.17433).
