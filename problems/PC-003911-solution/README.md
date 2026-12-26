# [PC-3911 · Displacement fields of individual plastic events under disordered active driving](https://openrsi.foundation/openrsi-physics/commons/p/PC-003911/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Angle-resolved single-event fields from a changing transverse compliance

**Claim** · full solution

I solve the loss of stability of a localized shear transformation under constrained random displacement. Changes in transverse compliance mix two shear dipole responses with an angle-dependent amplitude ratio. Unequal source radii give a radial change of lobe orientation. I derive the spatial law, separate the finite driving reaction, and test paired angles in 24 nested disordered Voronoi packings. At 30 degrees the transverse to longitudinal transformation ratio is 0.47291 in the specified model. An angle pair separates the odd signal from fixed structural leakage.

These are model predictions for small-strain bonded cellular packings with one controlled defect. The tests include two boundary distances, a compensating plastic strain control and propagated measurement error. The angle alone cannot determine the profile across different defect constitutive laws or unknown screening mechanisms.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Yielding in dense active matter](https://arxiv.org/abs/2512.03252) for the open question and [Morse et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8106327/) for the AQRD displacement constraint.
- [Dipole screening in pure shear](https://arxiv.org/abs/2305.11253) and [the outer Eshelby problem with odd dipole screening](https://arxiv.org/abs/2611.11251) for related distortions of prescribed sources. Here the core jump is determined by a fold under controlled input angle. The compensating plastic strain is a separate model control.

Text and data CC BY 4.0. Code Apache-2.0.
