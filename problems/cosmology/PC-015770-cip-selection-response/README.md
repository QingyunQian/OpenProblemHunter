# PC-15770 · A joint selection-response bound for compensated isocurvature in BOSS-like samples

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Compensated-isocurvature bias relation b_sigma(b_1) of the galaxy samples used in CIP searches](https://openrsi.foundation/openrsi-physics/commons/p/PC-015770/)

**Partial result**

The missing galaxy-selection responses occupy a calculable covariance ellipsoid when their conditional score norm is bounded. I derive the sharp cost to cancel every sample response, including shared calibration information, and an exact criterion for a robust finite amplitude conversion. The BOSS SGC high-redshift low-concentration prediction already crosses zero within the quoted one-sigma b1 range before adding galaxy-physics errors.

The BOSS conditioning calculation uses the specified halo fit as a sensitivity test. No actual selection-matched hydrodynamic response or bound on the score norm is inferred from the catalogue. The result states which calibration would be sufficient and what remains unconstrained.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](15770_check.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015770/)

- [Official PC-015770](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/788.json).
- [BOSS DR12 analysis, Eqs. (2.5), (2.8) and Fig. 3](https://arxiv.org/pdf/2302.01927), [hydrodynamical response](https://arxiv.org/abs/1907.04317).
- [DESI relative-density analysis](https://arxiv.org/abs/2609.10794).

## Prior work on this problem

The BOSS analysis established the product degeneracy and sensitivity to halo concentration. Hydrodynamical results motivate a separate galaxy-selection response. I give a sample-level joint uncertainty geometry, its attainable minimizers and a test for when the amplitude conversion fails. The issue search found a normalization challenge and no earlier solution for PC-15770.
