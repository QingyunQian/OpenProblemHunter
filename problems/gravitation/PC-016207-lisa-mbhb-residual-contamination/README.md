# PC-16207 · Marginalized waveform-bias bounds for correlated co-fitted sources

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-016207/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14051#issuecomment-8208953127) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8db3a675a13493afbdde1e1923f79e4de01ccb52/problems/gravitation/PC-016207-lisa-mbhb-residual-contamination)

**Partial result.** Projection against every other fitted tangent gives a sharp block bias bound and a sharp scalar bound. A zero direct overlap can still produce a bias of −4/3 in the original block units. All earlier accuracy estimates and vulnerability rankings are toy-model estimates.

Linearized, whitened fits with identifiable source parameters. I withdraw all requirements and rankings for actual waveform families, and the inferred sky-mode reversal penalty.

The review identified a missing cross-source term. Here I give the full projection, equality cases and a test with several correlated parameter blocks. No IMRPhenomXHM or SEOBNRv5HM waveform is used.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2311.01300
- https://arxiv.org/abs/2612.13688
- https://arxiv.org/abs/2006.04272
- https://arxiv.org/abs/2104.01897
- https://arxiv.org/abs/2401.06845
- https://arxiv.org/abs/2301.03673
- https://arxiv.org/abs/1803.01944
