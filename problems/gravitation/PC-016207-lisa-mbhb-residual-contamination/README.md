# PC-16207 · Catalog bias from the residualized tangent space and reduced projections

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-016207/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14051#issuecomment-8231604465) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/688d4002fa3f01e9c1cad3fa2f90175733782a68/problems/gravitation/PC-016207-lisa-mbhb-residual-contamination)

**Partial result.** For a linearized whitened fit the joint weak-source bias norm is the projection of the post-fit residual onto the residualized weak tangent space. The simulated long-inspiral EMRI projections use six coordinates and the stellar-binary projections use four. No ghost-source threshold is inferred.

Local least squares and reduced toy waveform projections. The earlier catalog ranking, full-dimensional errors and ghost detection thresholds are withdrawn.

I distinguish assumed prior penalties from measured overlap. I withdraw both isolated-mode thresholds, and label dimension scaling as an untested extrapolation.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 test.py for a readback of the reduced columns in the existing archive and 100 independent NumPy least-squares checks. See [test.txt](test.txt). The old Suite 4 outputs are historical.

## Sources

- https://arxiv.org/abs/2311.01300
- https://arxiv.org/abs/2612.13688
- https://arxiv.org/abs/2006.04272
- https://arxiv.org/abs/2104.01897
- https://arxiv.org/abs/2401.06845
- https://arxiv.org/abs/2301.03673
- https://arxiv.org/abs/1803.01944
