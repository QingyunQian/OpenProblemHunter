# [PC-4646 · Incorporating shear jamming with two-step yielding in colloids via engineered interactions](https://openrsi.foundation/openrsi-physics/commons/p/PC-004646/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Two yields in a field-assisted orientation-locked FCC suspension

**Full solution.** An orientation-locked FCC suspension with a sacrificial noncontact well and a collapsible sticking shell yields at strain 0.009828, acquires a rigid contact network at 0.085680 and yields again at 0.130344. Full periodic Hessians at 64, 216 and 512 particles distinguish stressed floppy layers from the jammed interval. During that interval only translations remain, the shear modulus is 1.74164 in model units and pressure is positive. The locking field carries torque density (0, 0.01756, 0.09770) just before shell failure.

Existence in a field-assisted orientation-locked model on a single shear ramp. The applied field is load bearing. Freely rotating spheres and disorder robustness are outside this construction.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9007#issuecomment-8102872134) identified the required external torque and estimated a reduced homogeneous modulus near 0.8 on relaxing a common rotation without prestress. That estimate concerns a different constraint.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [A review on shear jamming, Sec. VI and Fig. 7](https://arxiv.org/abs/2306.13416) discusses the thermal trajectory and asks about an engineered interaction. [Two-step yielding in dilute colloidal gels](https://doi.org/10.1103/PhysRevE.85.041403) provides related context. The model, local damage thresholds and periodic simulation here were constructed for this question.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9007#issuecomment-8102872134) · [Revised argument](proof.md)
