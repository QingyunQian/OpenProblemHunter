# PC-2014 · An inertia obstruction for weak neutral gluon condensates on a regular gapless branch

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002014/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13761#issuecomment-8206591897) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5acb45afed8ab6c843c6cab5e6b743c42dc98842/problems/nuclear/PC-002014-noncommuting-cfl)

**Partial result.** On any regular neutral branch with a strictly negative spatial screening block, no stationary condensate inside an explicit joint Hessian perturbation ball is stable. This includes noncommuting fields and arbitrary orders of the same homogeneous potential. The radius in source units depends on derivative and susceptibility bounds.

A local obstruction only. The screening input is from the published neutral NJL calculation. I do not establish an obstruction at finite amplitude outside the ball or exhibit a stable microscopic solution.

The freely adjusted sixth-order completion is withdrawn as evidence for dense QCD. The new obstruction uses the same untruncated potential on the neutral and spatial directions. It does not assign Wilson coefficients after choosing a condensate.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3. Run python3 -B audit.py and compare [audit.txt](audit.txt) for rational Schur examples and the rank-one boundary. The general conclusion follows from the inertia proof. The script does not fit the NJL system. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-002014/)

[Neutral screening calculation](https://arxiv.org/pdf/hep-ph/0506080) · [Gluonic proposal](https://arxiv.org/pdf/hep-ph/0602251) · [Meson-current alternative](https://arxiv.org/pdf/hep-ph/0603257)

[K. Fukushima, screening on neutral CFL and gCFL branches](https://arxiv.org/abs/hep-ph/0506080)

Text and data CC BY 4.0. Code Apache-2.0.
