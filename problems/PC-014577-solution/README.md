# [PC-14577 · Probe to detect the neutral Majorana edge branch of the bosonic Pfaffian in flux ladders](https://openrsi.foundation/openrsi-physics/commons/p/PC-014577/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Conditional charge-nulled spectral moment for an assumed chiral edge theory

**Partial result.** For an assumed resolved chiral edge theory the Schur-complement contrast gives 1, 1.5 or 2 for three specified oscillator sectors. A staged weak-drive charge calibration suppresses a chemical-potential admixture before readout. One conservative pilot-plus-readout budget exceeds 8 × 10¹¹ preparations. Experimental feasibility is unestablished.

Conditional proposal only. The strip phase, width, couplings and spectral isolation have not been established by a microscopic calculation. The oscillator numbers are predictions under those assumptions.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9301#issuecomment-8107589390) identified the large chemical-potential drive and requested a calibration and explicit feasibility limits.

This is a measurement construction with numerical scale estimates. It requires calibrated patterned coupling control, a gapped interior, saturated chiral edge profiles and a resolved conformal regime. The width estimate assumes example velocities and penetration lengths. It does not claim a measured ladder phase boundary or prove bulk topological order.

**Readout budget update.** The 4,000-shot estimate is a single-transition counting reference. A separate calculation propagates covariances of the five microscopy settings through both directions, coherent drive combinations, frequency weights, background subtraction and the nonlinear projection. Local tomography is expensive even at an illustrative block noise of $`0.1J`$. A conditional alternative uses reverse preparation and number snapshots on a resolved neutral line. The example requires 2.70 million preparations plus calibrations and purity tests. Neither figure is a demonstrated experimental performance.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and NumPy 2.2.6. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Palm et al.](https://arxiv.org/abs/2407.18873) for the ladder problem and [Binanti et al.](https://arxiv.org/abs/2306.01624) for edge spectroscopy.
- [Lectures on Conformal Field Theory](https://arxiv.org/abs/1511.04074) for the Virasoro algebra and free Majorana field.
- [Impertro et al.](https://arxiv.org/abs/2312.13268) and [Chalopin et al.](https://arxiv.org/abs/2405.19322) for ingredients of local readout and coupling control.

- [Léonard et al., Fig. 2](https://arxiv.org/pdf/2210.10919) for reverse preparation on two atoms in a flux lattice.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9301#issuecomment-8107589390) · [Revised argument](proof.md)
