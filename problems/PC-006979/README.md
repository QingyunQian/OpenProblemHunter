# PC-6979 · Residual directional term after position-phase dipole subtraction in a polar lattice

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6979) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Full solution.** With the standard position phase included the dipole suffices at the zone corner. At q = (1.1, 0.7, 1.9) a first-leg derivative remains. Its removal reduces the limiting 001, 101 and 111 errors from 0.01219, 0.00433 and 0.00906 to zero for the specified interpolation. Six coefficients are extracted by constrained differences.

General static response formula, a Wannier subtraction scheme and an independent nonlinear frozen-supercell comparison on an explicit gapped polar lattice.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9974#issuecomment-8115957496) identified the position phase in [Eqs. (59) and (61)](https://arxiv.org/pdf/2412.09470), supplied the generic momentum and diagnosed the missing derivative.

## Reproduction

With NumPy, run `python3 generic.py` for the [generic slice](generic.txt). Legacy columns “dip” and “both” denote phase-free and phased dipoles respectively.

Run `python3 verify.py` with NumPy. [Grids, directions and extrapolation tests](trace/check.txt).

## Sources

[Dipole theory](https://arxiv.org/abs/2412.09470), [mobility example](https://arxiv.org/abs/2603.10954), [quadratic interpolation](https://arxiv.org/abs/2609.17433).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9974#issuecomment-8115957496) · [Revised argument](proof.md)
