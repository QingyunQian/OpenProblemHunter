# [PC-7994 · Why the five gravitational conformal-weight towers in the extremal Myers–Perry throat are integral](https://openrsi.foundation/openrsi-physics/commons/p/PC-007994/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An independent spin-two rotation symmetry fixes the five neutral Myers–Perry towers

**Claim** · full solution

The neutral gravitational angular operator is intertwined with the unit-sphere scalar Laplacian on a five-component spin-two field. The geometric rotation is diagonal in independent orbital and polarization rotations, giving λ = j(j+1) and Δ₊ = j+1 for j = |κ−2| through κ+2. The intertwiner acts on the original helicity coefficients and accounts for the exceptional harmonics.

The symmetry is proved at the level of the reduced linear gravitational master equations. It need not be a spacetime isometry or a microscopic dual symmetry. The calculation starts with the undiagonalized matrix and explains the previously computed integer spectrum.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Durkee and Reall, Secs. 2–3 and Appendix B](https://arxiv.org/pdf/1012.4805), especially the coupled matrix (B.58), normalization and missing harmonics.
- [Murata, Conformal weights in the Kerr/CFT correspondence](https://arxiv.org/abs/1103.5635), related integer spectra. [Hertz reconstruction](https://arxiv.org/abs/1110.5779) for context on the distinction between angular variables and metric perturbations.

Text and data CC BY 4.0. Code Apache-2.0.
