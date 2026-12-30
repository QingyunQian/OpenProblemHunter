# PC-13600 · Temperature-corrected NaK box losses and a failed mixed-spin transfer test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013600/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13901#issuecomment-8207962459) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/02387094ce9bcf2a473d72856cf8602402914d6e/problems/atomic-molecular/PC-013600-dark-window-return)

**Partial result.** At 140 nK the modeled weak loss is 0.808 and Q is 11.28 on ten p-wave measurements with free normalization. The best extra hazard is about 1764/s but the scan does not establish its necessity. An 80% s-wave transfer predicts bright/dark enhancement of 3.26 at this rate, at odds with the mixture null.

The conditional return kinetics and first-exit model leave the absolute rate and mixed-spin observations unresolved.

Bause et al. give the 140 nK scale and the mixed-spin control. I correct the temperature in both integrals, retain 500 nK only as a sensitivity check and add the separate s-wave calculation requested in review.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SciPy and NumPy. Compare the [output](check.txt). The output includes three resolutions, three temperature controls and the original digitized numbers. The cited figures are the measurement source.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-013600/)

- [Gersema et al.](https://arxiv.org/pdf/2103.00510), Figs. 2–4 and discussion.
- [Bause et al.](https://arxiv.org/pdf/2103.00889), Sec. IV, Fig. 4 and Appendices B–E.
- [Jóźwiak and Karman](https://arxiv.org/pdf/2610.41075), Table I and Figs. 2–4.
