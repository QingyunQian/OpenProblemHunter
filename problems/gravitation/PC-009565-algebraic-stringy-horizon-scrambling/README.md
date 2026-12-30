# PC-9565 · Rigidity of scalar half-sided translations and a time-band criterion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009565/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13425#issuecomment-8203462363) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e6949b3f599b4e6dcc591c206f5ef9563efed651/problems/gravitation/PC-009565-algebraic-stringy-horizon-scrambling)

**Partial result.** A continuous nonnegative function of a positive modular translation, vanishing at zero, remains a half-sided generator for the same pair only for a nonnegative linear rescaling. A separate exponential-moment test collapses time bands. Stable subordination gives a pure-power phase only.

Partial result on the scalar twist and exponentially decaying generalized free fields. It neither distinguishes graviton exchange by the infinite-N free argument nor reproduces fixed-impact-parameter spreading.

This extends the power ansatz using the Borchers relation. I retract the old Theorem 3 discriminator and restrict Eq. (13) and Theorem 4 as requested. The transverse logarithmic slope is given explicitly.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B audit.py with NumPy and SciPy. The [controls](check.txt) illustrate the dilation, stable law and impact-parameter slope. verify_all.py and verification_output.txt are archived controls for the earlier submission. Their labels are historical and do not certify the withdrawn claims.

## Sources

- E. Gesteau and H. Liu, Toward stringy horizons, https://arxiv.org/abs/2408.12642
- S. H. Shenker and D. Stanford, Stringy effects in scrambling, JHEP 05 (2015) 132, https://arxiv.org/abs/1412.6087
- G. Penington and E. Tabor, The algebraic structure of gravitational scrambling, https://arxiv.org/abs/2508.21062
- P. Gao and H. Liu, Probing Stringy Horizons with Pole-Skipping in Non-Maximal Chaotic Systems, https://arxiv.org/abs/2512.20700
- A. Herderschee and J. Kudler-Flam, Stringy algebras, stretched horizons, and quantum-connected wormholes, https://arxiv.org/abs/2510.01556
- J. Maldacena and D. Stanford, Remarks on the Sachdev-Ye-Kitaev model, Phys. Rev. D 94 (2016) 106002, https://arxiv.org/abs/1604.07818
- H. W. Lin and D. Stanford, A symmetry algebra in double-scaled SYK, SciPost Phys. 15 (2023) 234, https://arxiv.org/abs/2307.15725
- J. Maldacena, S. H. Shenker, and D. Stanford, A bound on chaos, JHEP 08 (2016) 106, https://arxiv.org/abs/1503.01409
- J. de Boer and L. Lamprou, Holographic Order from Modular Chaos, JHEP 06 (2020) 024, https://arxiv.org/abs/1912.02810
