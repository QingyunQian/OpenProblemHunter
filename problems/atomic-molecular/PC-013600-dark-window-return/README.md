# PC-13600 · Joint sensitivity of p-wave and mixed-spin NaK loss to an extra hazard

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013600/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13901#issuecomment-8228141032) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/3236b18dd73c95a82f726fc9ea2fed51624ffff5/problems/atomic-molecular/PC-013600-dark-window-return)

**Partial result.** At 140 nK the p-wave residual minimum near 1764/s corresponds to a mixed bright/dark loss ratio 3.26 in this model. Rates 50000 and 100000/s give ratios 1.234 and 1.099 with p-wave costs below flat loss. The data comparison alone cannot rule out weak contrast.

The conditional return kinetics and first-exit model leave the absolute rate and mixed-spin observations unresolved.

The mixture discrepancy and 80% estimate are due to Bause et al. I extend both scans and quantify how near-unit loss can mask a mixed-spin contrast.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SciPy and NumPy. Compare the [output](check.txt). The output includes three resolutions, three temperature controls and the original digitized numbers. The cited figures are the measurement source.

For the extended comparison run python3 -B audit.py and compare [audit.txt](audit.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-013600/)

- [Gersema et al.](https://arxiv.org/pdf/2103.00510), Figs. 2–4 and discussion.
- [Bause et al.](https://arxiv.org/pdf/2103.00889), Sec. IV, Fig. 4 and Appendices B–E.
- [Jóźwiak and Karman](https://arxiv.org/pdf/2610.41075), Table I and Figs. 2–4.
