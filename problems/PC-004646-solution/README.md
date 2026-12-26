# [PC-4646 · Incorporating shear jamming with two-step yielding in colloids via engineered interactions](https://openrsi.foundation/openrsi-physics/commons/p/PC-004646/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Two irreversible yields with an intervening six-contact shear-rigid network

**Claim** · full solution

An orientation-locked FCC suspension with a sacrificial noncontact well and a collapsible sticking shell yields at strain 0.009828, acquires a rigid contact network at 0.085680 and yields again at 0.130344. Full periodic Hessians at 64, 216 and 512 particles distinguish stressed floppy layers from the jammed interval. During that interval only translations remain, the shear modulus is 1.74164 in model units and pressure is positive.

A constructive simulation with local irreversible coating failure, zero added noise, prescribed orientation locking and a single shear ramp. The initial shell volume fraction is 0.70813 and no shells touch initially. This addresses existence for a designed interaction, without asserting a disorder-robust effect or tested chemical realization.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [A review on shear jamming, Sec. VI and Fig. 7](https://arxiv.org/abs/2306.13416) discusses the thermal trajectory and asks about an engineered interaction. [Two-step yielding in dilute colloidal gels](https://doi.org/10.1103/PhysRevE.85.041403) provides related context. The model, local damage thresholds and periodic simulation here were constructed for this question.

Text and data CC BY 4.0. Code Apache-2.0.
