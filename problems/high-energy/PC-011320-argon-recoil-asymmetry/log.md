# Research log for PC-11320

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Both source lines use the same recoil cuts to permit arbitrary intensities. I checked the two coupling rectangles, propagated a bound on differential distortions, then conditioned the test on the total count.

## Verification

The mass-dependent cross term is retained. Both physical windows are below both line endpoints. The coupling denominator stays positive, so the linear-fractional extrema lie at vertices. At 1.5% relative shape error the two worst asymmetries lie on opposite sides of the decision cut with at least the stated margin.

## Scope

This is a proposed experiment and an analytic separation theorem, without new event data. The correction tolerance is a requirement to verify with calibrated templates. Neither the statistical precision nor detector performance is asserted to have been achieved, and no conclusion about the branch realized in nature is drawn.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011320/)

- [Official PC-011320 problem](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/566.json).
- [Standard Model Tested with Neutrinos, Eqs. (1)–(4)](https://arxiv.org/pdf/2504.05272).
- [Source line energies in the light sterile neutrino white paper](https://doi.org/10.1088/1361-6471/ad307f).

## Prior work on this problem

The fit of arXiv:2504.05272 supplies the effective-coupling convention and allowed regions. Electron-capture sources are established. I derive a closed two-window separation over both full rectangular envelopes, independent of the intensities of the two argon lines, with an explicit distortion budget. No earlier solution appeared under this question ID.
