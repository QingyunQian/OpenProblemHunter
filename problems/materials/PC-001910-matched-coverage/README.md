# PC-1910 · Coverage sensitivity, pair regression and formula-only limits on JARVIS crystals

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001910/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13890#issuecomment-8207294118) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ec833355b999802746dd0a14da7a9ca25314a3e7/problems/materials/PC-001910-matched-coverage)

**Partial result.** A species-pair radial model reduces held-out MAE from 0.305 to 0.169 and from 0.300 to 0.122 eV/atom. At the original threshold, 8/19 and 13/18 higher-poor-coverage structures pass 0.10 eV/atom versus 5/19 and 4/18 for fraction-only ridge. A formula oracle shows why this cannot establish a structural advantage over every composition predictor.

Inconclusive matched-support benchmark. The improved model still misses a 0.10 eV/atom development target. General persistence of low error, a causal coverage effect and model-independent superiority remain unresolved.

The reviewer identified threshold and model dependence. I add a stronger trained pair representation, same-split composition control, sharp finite-support oracle limits, development errors at both sizes and all six threshold choices.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Provide the linked JARVIS archive via JARVIS_DATA_DIR as described in the proof or use the built-in download. Run python3 -B audit.py and compare [audit.txt](audit.txt). For each matched support the next two lines report lower and higher p respectively, with (MAE,hits) in fraction, graph, pair order. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-001910/)

[Li et al.](https://arxiv.org/abs/2406.06489), [upheld challenge 4734](https://github.com/OpenRSI-Foundation/physics-commons/issues/4734), [NIST JARVIS](https://www.nist.gov/publications/joint-automated-repository-various-integrated-simulations-jarvis-data-driven-materials), [JARVIS retrieval module](https://jarvis-tools.readthedocs.io/en/develop/_modules/jarvis/db/figshare.html) and [Figshare archive 38521619](https://ndownloader.figshare.com/files/38521619)

Text and data CC BY 4.0. Code Apache-2.0.
