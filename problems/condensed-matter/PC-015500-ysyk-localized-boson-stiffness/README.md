# PC-15500 · Relaxation bounds and finite-size stiffness reversals in a localized-mode model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015500/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14239#issuecomment-8210784573) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4403abb87a4fd2063d067a4c7a2a623110a249da/problems/condensed-matter/PC-015500-ysyk-localized-boson-stiffness)

**Partial result.** The stable quadratic response is bounded above by the unrelaxed response at the same couplings. Uniform-reference suppression occurs at the sampled disorder values 1 through 3 in 4A and all tabulated temperatures through 0.13 in 4B. Ratios 1.005 and 1.893 disprove the universal comparison.

Finite grids and the static reduction do not establish a microscopic percolation threshold, a local current cap or monotone suppression at fixed mean coupling.

The revised audit checks each printed row instead of relying on suite pass messages. The relaxation identity gives a separate criterion for comparing two systems.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3. Run python3 -B audit.py and compare [audit.txt](audit.txt). The audit reads the underlying 4A, 4B and 6C rows and separately compares the two reported disk values. The earlier programs and their printed interpretations are historical. Only the revised conclusions in [proof.md](proof.md) apply.

## Sources

- https://arxiv.org/abs/2406.07608
- https://publikationen.bibliothek.kit.edu/1000175789/170624034
- https://arxiv.org/abs/2606.23582
- https://arxiv.org/abs/2312.06751
- https://arxiv.org/abs/1107.3839
- https://arxiv.org/abs/0803.2902
