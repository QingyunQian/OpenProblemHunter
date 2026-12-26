# [PC-4702 · Collective-mode damping rates of a thermo-optic photon condensate coupled to dye dynamics](https://openrsi.foundation/openrsi-physics/commons/p/PC-004702/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Damping poles of three spatial photon-condensate modes with dye exchange and retarded heat

**Claim** · full solution

For a specified 37 GHz continuous-pump benchmark I find dipole, breathing and quadrupole amplitude damping rates about 7.81, 15.75 and 15.66 per ns. The microscopic gain and absorption almost cancel at the condensate line. Their difference at the excited lines dominates the damping in this case. I give the coupled spatial pole calculation, observable residues and sensitivity to dye spectra and pump conditions.

Model-resolved predictions at coherent mean-field order for a stationary condensate. The numerical example combines identified source parameters with a specified participation-area mapping, quench probability, pump profile and thermal rim. No unique experimental damping follows from the question alone. Thermal photon fluctuations and delayed quenching are outside this closure.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12.3 with NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

[Stein, Vewinger and Pelster](https://arxiv.org/pdf/1906.06214) pose the missing-damping question. [Kirton and Keeling](https://arxiv.org/abs/1303.3459) give the nonequilibrium molecular approach. [Sazhin et al.](https://arxiv.org/pdf/2403.04705) provide single-mode exchange scales used here. [Krauß et al.](https://arxiv.org/abs/2510.05917) treat multimode populations.

Text and data CC BY 4.0. Code Apache-2.0.
