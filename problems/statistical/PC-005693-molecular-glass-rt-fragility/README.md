# PC-5693 · Temperature deletion and split-run sensitivity of molecular glass fragility estimates

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005693/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14385#issuecomment-8212574490) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e5abb829cd5041df2c894409a6e5c91e2c3fcb2a/problems/statistical/PC-005693-molecular-glass-rt-fragility)

**Partial result.** After a split-run and duration screen the atomic sbb-trimer m2.5 estimates are 5.807 at P30 and 4.221 at V116. Conditional single-temperature deletion ranges are [5.710,5.864] and [4.186,4.356]. Several earlier comparisons no longer have enough coverage.

I withdraw the causal theorem, universal ordering and quantitative pressure amplification law. The result is a sensitivity analysis of existing trajectories with no equilibrium or infinite-size inference.

The reviewer identified reversals, short low-temperature runs and size dependence. The analysis now screens raw trajectories before pooling and reports missing estimates along with deletion ranges.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 standard library. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2506.21290 (R. Simon, J.-L. Barrat, and L. Berthier, Molecular motion at the experimental glass transition, Phys. Rev. X 16, 011035 (2026))
- https://arxiv.org/abs/2608.20049 (K. Ramdin and E. Lerner, Effect of molecular constraints on vibrational and quasilocalized excitations in glasses, 2026)
- https://arxiv.org/abs/0809.0163 (S.-H. Chong and W. Kob, Coupling/decoupling between translational and rotational dynamics in a supercooled molecular liquid, Phys. Rev. Lett. 102, 025702 (2009))
- https://arxiv.org/abs/cond-mat/0309579 (G. Tarjus, D. Kivelson, S. Mossa, and C. Alba-Simionesco, Disentangling density and temperature effects in the viscous slowing down of glassforming liquids, J. Chem. Phys. 120, 6135 (2004))
