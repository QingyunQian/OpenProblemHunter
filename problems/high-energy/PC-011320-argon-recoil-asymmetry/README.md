# PC-11320 · A flux-independent recoil test separating the two neutrino–electron coupling regions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Resolving the vector-axial neutral-current coupling degeneracy with neutrino-electron elastic scattering](https://openrsi.foundation/openrsi-physics/commons/p/PC-011320/)

**Partial result**

Two reflected recoil windows at an argon-37 neutrino source give disjoint asymmetry ranges for the two reported coupling rectangles. I give a sufficient accuracy criterion on the full folded yields, including momentum-dependent corrections, and a conditional count test independent of source normalization.

This is a proposed experiment and an analytic separation theorem, without new event data. The correction tolerance is a requirement to verify with calibrated templates. Neither the statistical precision nor detector performance is asserted to have been achieved, and no conclusion about the branch realized in nature is drawn.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](11320_check.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011320/)

- [Official PC-011320 problem](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/566.json).
- [Standard Model Tested with Neutrinos, Eqs. (1)–(4)](https://arxiv.org/pdf/2504.05272).
- [Source line energies in the light sterile neutrino white paper](https://doi.org/10.1088/1361-6471/ad307f).

## Prior work on this problem

The fit of arXiv:2504.05272 supplies the effective-coupling convention and allowed regions. Electron-capture sources are established. I derive a closed two-window separation over both full rectangular envelopes, independent of the intensities of the two argon lines, with an explicit distortion budget. No earlier solution appeared under this question ID.
