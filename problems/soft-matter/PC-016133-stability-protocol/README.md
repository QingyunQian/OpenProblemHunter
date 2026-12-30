# PC-16133 · A pressure-jump predictor of hard-sphere glass stability

**Partial result.** The validated quantity is the empirical constant-pressure fit on the digitized data. The fixed-volume curve is an untested conjecture. It inserts the plateau scale $C=100$ and contains no density-change variable. Matched isochoric stability measurements are still required.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-016133/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For the bulk additive hard-sphere model and the abrupt pressure-jump protocol of Fullerton and Berthier, a four-coefficient response to the preparation and final pressures predicts log₁₀ S with 0.138 root-mean-square error when each preparation is left out as a group. A single jump coefficient gives 0.564. The isobaric fit does not test a fixed-volume mechanism.

Run `python3 -B verify.py` with NumPy on [the digitized estimates](derived.tsv). An optional [extraction script](extract.py) rebuilds these estimates from the linked paper with `python3 -B extract.py paper.pdf` and Poppler pdftocairo 24.02.0. It checks the PDF hash before reading the vector paths. The table is a new digitization of published simulation results. The paper and original data remain with their authors.

## Sources and scope

- [Fullerton and Berthier, Density controls the kinetic stability of ultrastable glasses](https://arxiv.org/pdf/1706.10081), Figures 1–2 and 5 and the constant-volume discussion on pp. 3 and 5. All numerical observations used for calibration and assessment come from this work.
- [Identifying the relevant parameters in design strategies for stable glasses](https://arxiv.org/pdf/2605.12127), discussion of two-step expansion and comparisons with hyperuniformity. No points from this different preparation protocol enter the fit.

Text and data CC BY 4.0. Code Apache-2.0.
