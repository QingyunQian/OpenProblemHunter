# PC-1910 · Paired site-coverage effects with held-out errors of 0.090 and 0.055 eV per atom

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001910/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13890#issuecomment-8233765660) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/80571a7c380d3924a29d6ae0509dd5d4c611e468/problems/materials/PC-001910-matched-coverage)

**Partial result.** On 2500 held-out crystals with at most four elements the new site network gives MAE .09009 and .05488 eV/atom at 20000 and 55000 training structures. For formulas spanning the coverage split, mean high-minus-low p errors are −.03859 [−.11416,.00678] and −.01897 [−.06256,.01429]. Both intervals include zero.

This estimates a matched association on limited support for one trained predictor per size. The sign is not resolved at either size. The experiment does not identify an independent causal effect or a general transfer guarantee.

Following the reviewer I replace the inaccurate pair model with a learned local model. The matched contrast weights each formula equally. This revision keeps the split and coverage statistic fixed.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Set JARVIS_DATA_DIR to a directory containing 38521619.zip (hash checked by train.py). With CPU PyTorch, NumPy and SciPy and one BLAS thread, run python3 train.py then compare [training and paired residuals](train.txt). Run python3 bootstrap.py on train.txt for the [independent aggregation](paired.txt). The older predictors are reference baselines.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-001910/)

[Li et al.](https://arxiv.org/abs/2406.06489), [upheld challenge 4734](https://github.com/OpenRSI-Foundation/physics-commons/issues/4734), [NIST JARVIS](https://www.nist.gov/publications/joint-automated-repository-various-integrated-simulations-jarvis-data-driven-materials), [JARVIS retrieval module](https://jarvis-tools.readthedocs.io/en/develop/_modules/jarvis/db/figshare.html) and [Figshare archive 38521619](https://ndownloader.figshare.com/files/38521619)

https://arxiv.org/abs/2406.06489 (reviewer benchmark)

Text and data CC BY 4.0. Code Apache-2.0.
