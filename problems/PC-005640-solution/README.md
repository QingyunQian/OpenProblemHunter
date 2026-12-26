# [PC-5640 · Photonic counterpart of the topological image magnetic monopole effect](https://openrsi.foundation/openrsi-physics/commons/p/PC-005640/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A dimerized Chern stack with a mass-odd magnetic image in vacuum

**Claim** · full solution

A side face with a single zone-boundary cone can be dimerized and coupled to alternating crossed electric ports on a high-impedance cover. I derive the antisymmetric admittance from the surface resolvent and prove that the magnetic field odd under mass reversal tends to the mirror monopole field of each end of a short charged wire. Direct Maxwell integration and a depth-resolved alternating Chern lattice check give relative vector errors below 6.8% at six scan points for a finite design, falling below 0.11% in the scaled surface test.

This is a passive coupled-resonator construction with a narrow-band, weak-loading near-field limit. It requires phased port coupling and sufficiently small evanescent backing admittance. The amplitude is nonuniversal. I do not infer a quantized dc effect or claim experimental observation.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12.3, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Chen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12124350/) for the single-cone starting point and [Qi et al.](https://arxiv.org/abs/0811.1303) for the electronic image effect.
- [Owens et al.](https://arxiv.org/abs/1708.01651) for topological microwave resonator arrays and [Sievenpiper](https://my.ece.utah.edu/~dschurig/7/ECE_5350_and_6350_Fall_2014/Assignment_5_files/seivenpiper.pdf) for high-impedance surfaces.

Text and data CC BY 4.0. Code Apache-2.0.
