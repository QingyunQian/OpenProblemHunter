# [PC-1220 · Wave energy and kinetic field momentum in dispersive circulating dielectrics](https://openrsi.foundation/openrsi-physics/commons/p/PC-001220/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Wave-energy balance and a momentum identity for advected Lorentz oscillators

**Partial result.** The transported memory model gives the energy balance (1) and the exact first-moment identity (2). The integrated electromagnetic momentum is undetermined without the microscopic matter current.

Energy transport and a necessary momentum identity only. The previous momentum substitution, ring prediction and equations (3)–(4) are withdrawn.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9018#issuecomment-8103126859) identified the missing material current.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Silveirinha, Reexamination of the Abraham–Minkowski dilemma](https://doi.org/10.1103/PhysRevA.96.033831), [preprint](https://arxiv.org/abs/1702.05919), particularly Secs. II–IV and Eqs. (16), (30) and (31).
- [Partanen and Tulkki](https://arxiv.org/abs/2105.04053), abstract for related dispersive energy–momentum background.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9018#issuecomment-8103126859) · [Revised argument](proof.md)
