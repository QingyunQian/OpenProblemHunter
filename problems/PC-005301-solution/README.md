# [PC-5301 · Generality of motility-induced defect-charge symmetry breaking and arrested coarsening under competing orientational symmetries](https://openrsi.foundation/openrsi-physics/commons/p/PC-005301/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Nematic defect selection changes with self-ordering tetratic feedback

**Partial result.** Adding independent tetratic ordering in 48 new trajectories changes the charge pattern. At a = 4 and L = 96, increasing g from 0.08 to 1 raises the mean positive-half density from 0 to 13.74 per 10⁴ area on mesh 1 and from 1.09 to 9.04 on mesh 0.5 at time 240. The fall in positive integer density is mesh sensitive.

Finite-time evidence at two box sizes and two spacings. The earlier weak-feedback and weak-noise results remain controls. Permanent arrest and universal charge preference are unresolved.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9064#issuecomment-8105194580) suggested the growth term and reported the strong-feedback change in the defect population.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3 for summaries and optional C++17 for regenerating the trajectories. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Aprile et al., single-field nematopolar dynamics and Fig. 6](https://arxiv.org/abs/2607.07656) and [related restatement](https://arxiv.org/abs/2611.25959). The independent tetratic dynamics, feedback, pulsed noise, cluster definition, radial classification and simulation data are specific to this test.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9064#issuecomment-8105194580) · [Revised argument](proof.md)
