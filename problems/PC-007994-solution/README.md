# [PC-7994 · Why the five gravitational conformal-weight towers in the extremal Myers–Perry throat are integral](https://openrsi.foundation/openrsi-physics/commons/p/PC-007994/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An explicit intertwiner and independent rotations for neutral Myers–Perry gravitational modes

**Full solution.** The five towers and their spin-two organization are known from the Kaluza–Klein block in arXiv:1811.01288. Here an explicit intertwiner on the Durkee–Reall amplitudes conjugates the neutral angular operator to five scalar Laplacians and realizes independent orbital and polarization rotations within gravity.

The construction explains all neutral conformal weights and exceptional harmonics of the specified reduced gravitational equations, including the action mixing different base spins at fixed weight.

[Black Hole Spectroscopy and AdS₂ Holography](https://arxiv.org/pdf/1811.01288), Secs. 3.4 and 6.2, already derives the KK spectrum and explains its spin-two tensor product through global supercharges. Here the maps act directly on gravitational master amplitudes and require no supersymmetry generators. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9019#issuecomment-8103127989).

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Durkee and Reall, Secs. 2–3 and Appendix B](https://arxiv.org/pdf/1012.4805), especially the coupled matrix (B.58), normalization and missing harmonics.
- [Murata, Conformal weights in the Kerr/CFT correspondence](https://arxiv.org/abs/1103.5635), related integer spectra. [Hertz reconstruction](https://arxiv.org/abs/1110.5779) for context on the distinction between angular variables and metric perturbations.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9019#issuecomment-8103127989) · [Revised argument](proof.md)
