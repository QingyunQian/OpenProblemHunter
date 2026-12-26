# [PC-5301 · Generality of motility-induced defect-charge symmetry breaking and arrested coarsening under competing orientational symmetries](https://openrsi.foundation/openrsi-physics/commons/p/PC-005301/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Aster and negative-half selection survives tetratic feedback and weak polar noise

**Claim** · full solution

I tested a dry nematopolar field coupled to an independent advected tetratic order parameter, with and without weak noise. Across 67 trajectories and three box sizes the late nematic length stays near ten units under advection. At L = 192 the coupled model gives 9.78 negative halves and 4.70 positive integer cores per 10⁴ area, versus 0.11 positive halves and zero negative integers. Independent radial checks identify the positive integer cores as outward asters. The passive control coarsens much faster.

This is a finite-size numerical robustness test in the two specified extensions. The measured near-plateau has residual drift. I do not infer infinite-time arrest or universality. Minority defect densities are mesh sensitive. I chose the weak-noise option and no density fluctuations. The nematic halves are principal-increment director defects at the diagnostic resolution. A smooth nonvanishing polar lift on a loop only admits integral director charge.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3 for summaries and optional C++17 for regenerating the trajectories. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Aprile et al., single-field nematopolar dynamics and Fig. 6](https://arxiv.org/abs/2607.07656) and [related restatement](https://arxiv.org/abs/2611.25959). The independent tetratic dynamics, feedback, pulsed noise, cluster definition, radial classification and simulation data are specific to this test.

Text and data CC BY 4.0. Code Apache-2.0.
