# PC-10403 · Point-ion stripe widths in linear Debye–Hückel water above an ion-free dielectric

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10403) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** For a 0.003 C/m² stripe with neutral exterior, 298 K water (relative permittivity 78.4, screening length 1 nm), solid relative permittivity 4 and a monovalent ion at 0.65 nm, the full widths for 10%, 1% and 0.1% error are 4.42, 10.50 and 65.13 nm.

A fixed-charge continuum result. Molecular hydration and different patch chemistries remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9945#issuecomment-8115501026) points to [Stillinger](https://doi.org/10.1063/1.1732113) for the screened point source and [Hurd](https://doi.org/10.1088/0305-4470/18/16/011) for the algebraic lateral tail.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Widths and tail checks](trace/check.txt).

## Sources

[Question context](https://doi.org/10.2172/3019689), [molecular patch-spacing effects](https://doi.org/10.1021/acsnano.5c18643).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9945#issuecomment-8115501026) · [Revised argument](proof.md)
