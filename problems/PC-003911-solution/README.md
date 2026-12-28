# [PC-3911 · Displacement fields of individual plastic events under disordered active driving](https://openrsi.foundation/openrsi-physics/commons/p/PC-003911/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Conditional angle response of a prescribed two-compliance defect in a spring network

**Partial result.** Angle dependence is imposed through the assumed compliance coupling κ and vanishes for κ = 0 in the large-D limit. Unequal source radii produce the distance dependence of the lobe orientation.

The paired runs test propagation of an input jump through clamped spring networks. The angle law for spontaneously generated rearrangements remains untested.

These are model predictions for small-strain bonded cellular packings with one controlled defect. The tests include two boundary distances, a compensating plastic strain control and propagated measurement error. The angle alone cannot determine the profile across different defect constitutive laws or unknown screening mechanisms.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Yielding in dense active matter](https://arxiv.org/abs/2512.03252) for the open question and [Morse et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8106327/) for the AQRD displacement constraint.
- [Dipole screening in pure shear](https://arxiv.org/abs/2305.11253) and [the outer Eshelby problem with odd dipole screening](https://arxiv.org/abs/2611.11251) for related distortions of prescribed sources. Here the core jump is determined by a fold under controlled input angle. The compensating plastic strain is a separate model control.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9102#issuecomment-8105456216) · [Revised argument](proof.md)
