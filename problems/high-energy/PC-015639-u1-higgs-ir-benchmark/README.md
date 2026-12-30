# PC-15639 · A minimax lower bound on nonconstant residuals in the three-dimensional Higgs benchmark

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015639/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13543#issuecomment-8204491188) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c90217b7ac47cf87a9aeacc23cc83788c0784078/problems/high-energy/PC-015639-u1-higgs-ir-benchmark)

**Partial result.** In the eight tabulated SU(2) rows any constant plus a remainder requires a maximum remainder of at least 71.52 in the reported scaled units, or 57.34 even allowing independent two-error-bar shifts. The excess over U(1) can change sign with the map.

The residual is unexplained. I withdraw all isolated magnetic percentages, including those for strong transitions and for the critical-mass displacement. A magnetic coefficient cannot be extracted without an independent bound on the other terms.

The revised comparison treats the same-order perturbative contribution identified in review explicitly as an unknown nuisance. The envelope bound is deterministic on the table, with no independence assumption on statistical errors.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2205.07238
- https://arxiv.org/abs/2205.07241
- https://arxiv.org/abs/2405.18349
- https://arxiv.org/abs/hep-lat/9711048
- https://arxiv.org/abs/cond-mat/9704056
- https://arxiv.org/abs/hep-lat/9705003
- https://arxiv.org/abs/hep-lat/9610013
- https://arxiv.org/abs/hep-lat/9709053
- https://arxiv.org/abs/cond-mat/0109260
- https://arxiv.org/abs/hep-lat/9703004

[Higher-order thermal corrections, arXiv:2405.18349](https://arxiv.org/abs/2405.18349), Introduction.
