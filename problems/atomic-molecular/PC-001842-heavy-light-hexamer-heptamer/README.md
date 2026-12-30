# PC-1842 · Exact lowest antisymmetric hyperspherical channels for five and six heavy fermions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001842/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13884#issuecomment-8207956820) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1aede49c0ac58cd4096c965cc3c7f67ee9b19fd0/problems/atomic-molecular/PC-001842-heavy-light-hexamer-heptamer)

**Partial result.** For the relative regular polynomial sector with a distinguishable light particle the first alternating shell occurs at K=5 for five heavy fermions, with exactly 0− and 2−, and K=7 for six, with exactly 1−, 2− and 3−. For six the first 0− is K=9. The archived search therefore misses channels already at the lowest free degree.

Exact channel content and free kinetic barriers only. Contact singularities mix free shells. The existence of universal bound states and the interacting thresholds remain open.

The reviewer identified core nonconvergence and the invalid wave-packet inference. I withdraw the energy tables, scattering-length estimates and exclusions. In place of the incomplete scan I derive a degree-resolved antisymmetry test for arbitrary geometry.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/1612.09341
- https://arxiv.org/abs/1706.05623
- https://arxiv.org/abs/1812.11499
- https://arxiv.org/abs/1006.4720
- https://arxiv.org/abs/1208.2907
- https://arxiv.org/abs/1609.08342
- https://arxiv.org/abs/2205.01018
