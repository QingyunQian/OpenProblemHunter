# PC-2455 · Multiple numerical disk branches and the dependence of aspect ratio on continuation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002455/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13795#issuecomment-8206813455) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/03f806769d223da84c3f4c4a382b49648377a39b/problems/gravitation/PC-002455-einstein-vlasov-halo-disk-convergence)

**Partial result.** At identical pure-disk parameters L0=1.4778, two explicit continuations on the 96×48 grid give aspect ratios 0.60445 and 0.25402. At halo weight one and L0=1.20 the 72×36 values are 0.36377 and 0.41225. A one-seed comparison cannot establish superior flattening.

Finite-grid evidence for multiple solutions and a reproducible branch-selection test. No global fold locations, continuum multiplicity or optimal flattening comparison are asserted.

The second pure-disk branch pointed out in review invalidates the claimed ordering. I withdraw the old fold and extreme-halo tables and the asserted large-weight laws, and replace them with explicitly seeded continuations at four resolutions.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2310.00776
- https://arxiv.org/abs/1603.05404
- https://github.com/anderslogg/geco
