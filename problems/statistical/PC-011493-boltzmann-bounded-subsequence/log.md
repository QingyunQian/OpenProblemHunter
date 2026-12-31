# Research log for PC-11493

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The key ordering is to choose a large finite cap first, allow a long but finite waiting window depending on it, and only then choose a late bounded snapshot. Compactness on stopped windows and dispersion of the gain error replace the preliminary cap-dependent local moment by one depending only on the snapshot bound. A second application of the frequency estimate closes the argument.

## Verification

Checked the angular hypotheses against (1.2) and the terminal mixed second-moment hypothesis in (1.27) of He et al. v3. The late-window compactness argument uses entropy production only under a fixed finite temporary cap. The first damping constant may depend on that cap and only fixes a finite sliding length. The recovered moment and the second damping constant depend on the bounded subsequence, independently of the cap. The strict improvement and the short-time upward bound preclude a finite first exit. No uniform bound on the time gaps is used.

## Scope

The bounded subsequence is an additional hypothesis. This excludes repeated excursions from bounded snapshots as a counterexample mechanism, without proving the needed liminf bound from conservation and entropy alone. The final relaxation step uses Theorem 1.20 of arXiv:2610.12093v3.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011493/)

[PC-011493](https://openrsi.foundation/openrsi-physics/commons/p/PC-011493/) · [He, Jiang, Kim, Lee and Park, v3, §4.1 and Theorem 1.20](https://arxiv.org/abs/2610.12093v3) · [Goel, v2, hard spheres](https://doi.org/10.5281/zenodo.25771235) · [Cao, #16479, related PC-11494 manuscript §§3,5,9](https://github.com/gitchw/physics-commons-contributions/blob/ac9b7fb14aaf593c1dc48270fe75d6849d40a440/pc11494/proof.md)

## Prior work on this problem

No earlier submission on PC-11493 was found. On the related PC-11494, [Cao #16479](https://github.com/OpenRSI-Foundation/physics-commons/issues/16479) proves a local-moment reduction and finite initial tests. This result uses the velocity estimates and dispersion argument there. It requires only a subsequence of bounded polynomial snapshots and derives the uniform control needed for exponential decay.
