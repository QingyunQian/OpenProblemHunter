# [PC-4702 · Collective-mode damping rates of a thermo-optic photon condensate coupled to dye dynamics](https://openrsi.foundation/openrsi-physics/commons/p/PC-004702/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Pump-dependent spatial damping and instability in a trapped photon–dye–heat model

**Claim** · full solution

At fixed occupation the dipole, breathing and quadrupole amplitude dampings in inverse ns are (4.49, 8.13, 8.56) for uniform pumping, (10.48, 29.70, 25.23) for a Gaussian of width six oscillator lengths and (7.81, 15.75, 15.66) for a pump tailored to flatten inversion. At 2% exchange uniform pumping instead makes all three modes grow. The dominant uniform-inversion term is the known Kennard–Stepanov relaxation of Gladilin and Wouters, Eqs. (6)–(8), and the new calculation solves the heated, spatially saturated state and its coupled field, molecular and thermal poles.

Predictions for a stated large-occupation closure with specified rates and heat yield. Pump profile is a leading uncertainty. No unique device rates follow without its data. Stability checks for the new profiles include angular sectors 0 through 6 and pump width controls. Unstable-branch poles describe only linear growth or decay.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt).

## Sources

[Stein, Vewinger and Pelster](https://arxiv.org/pdf/1906.06214) pose the missing-damping question. [Kirton and Keeling](https://arxiv.org/abs/1303.3459) give the nonequilibrium molecular approach. [Sazhin et al.](https://arxiv.org/pdf/2403.04705) provide single-mode exchange scales used here. [Krauß et al.](https://arxiv.org/abs/2510.05917) treat multimode populations. [Gladilin and Wouters, Phys. Rev. A 101, 043814 (2020)](https://arxiv.org/pdf/2001.07137), Eqs. (6)–(8), establish the leading Kennard–Stepanov relaxation term.

Text and data CC BY 4.0. Code Apache-2.0.
