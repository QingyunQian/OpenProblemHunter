# Research log for PC-15770

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The halo-abundance and conditional selection terms were kept separate. The cancellation cost was derived with possible redundant constraints. The four-sample calculation checks conditioning without attributing a measured response to any bin.

## Verification

The conditional scores have zero mean at fixed halo. Orthogonal projection gives both the minimum score for a requested response and the remaining Gram matrix after calibration. The four numbers agree with Eq. (2.8) propagated through the stated halo line. Only SGC z3 crosses zero at one prior standard deviation.

## Scope

The BOSS conditioning calculation uses the specified halo fit as a sensitivity test. No actual selection-matched hydrodynamic response or bound on the score norm is inferred from the catalogue. The result states which calibration would be sufficient and what remains unconstrained.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015770/)

- [Official PC-015770](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/788.json).
- [BOSS DR12 analysis, Eqs. (2.5), (2.8) and Fig. 3](https://arxiv.org/pdf/2302.01927), [hydrodynamical response](https://arxiv.org/abs/1907.04317).
- [DESI relative-density analysis](https://arxiv.org/abs/2609.10794).

## Prior work on this problem

The BOSS analysis established the product degeneracy and sensitivity to halo concentration. Hydrodynamical results motivate a separate galaxy-selection response. I give a sample-level joint uncertainty geometry, its attainable minimizers and a test for when the amplitude conversion fails. The issue search found a normalization challenge and no earlier solution for PC-15770.
