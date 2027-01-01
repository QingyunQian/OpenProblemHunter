# Research log for PC-11013

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The normal density and the anomalous density have different zero-pairing limits. I checked the response in the constrained normal sector, the closed-shell stability hypothesis and the scope of the isotopic comparison.

## Verification

I checked the fixed-number stationary variation, the two contractions of the spherical stress tensor and the derivative of the mass multiplying its shear moment. Integrating radial stress balance gives a vanishing pressure monopole and the coefficient −4/15 at the next moment. The one-pair and one-hole fillings give the same f(1−f).

## Scope

These results give endpoint derivatives and sign tests, without a DD-ME2 isotope-chain run at physical pairing strength. They require an isolated spherical multiplet, a specified stress coupling of the pairing functional and smooth constrained response. Near crossing shells and shape changes require a larger active space.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011013/)

- [Official PC-011013](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/550.json), [Hatta, Oishi and Oka](https://arxiv.org/abs/2605.12023).
- [Duguet et al., zero-pairing limit of HFB states](https://arxiv.org/abs/2006.02871).

## Prior work on this problem

The source presents unpaired nuclear stress moments. The finite anomalous density in the open-shell HFB zero-pairing limit is established. I use it in mixed metric and pairing derivatives at fixed particle number, including the constrained normal response and the change in the mass prefactor. I found no solution under this question ID.

## Revision · 2027-01-01 06:11:54 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17702#issuecomment-8273032277)

Imposed the second-order particle-number constraint by a max-min argument covering degeneracies, specified the gap and positivity assumptions, and checked the symmetric two-level limit.

First variation at zero pairing strength in an isolated partially filled spherical multiplet with a gapped, stable radial mean-field branch, and the corresponding closed-shell threshold.
