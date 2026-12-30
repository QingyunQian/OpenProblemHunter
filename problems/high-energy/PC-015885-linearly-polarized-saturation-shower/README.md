# PC-15885 · Matched-scale calibration and ultraviolet closure of a phenomenological polarization evolution

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015885/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13793#issuecomment-8207060701) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/d7fc7f62d44b6ce2a2efd2a21f0471345cd1f2c5/problems/high-energy/PC-015885-linearly-polarized-saturation-shower)

**Partial result.** Across six matched benchmark values the ratio RMS falls from 0.11183 at depletion 2 to 0.01336 at 4. At fixed depletion 2, changing the azimuthal weight from cosine squared to cosine fourth moves the ratio at scaled momentum 0.3 and rapidity 4 from 0.52031 to 0.57641.

This is a family of phenomenological models. No derivation from JIMWLK, universal high-momentum limit of the old kernel or prediction of the fitted data is claimed.

The review supplied an alternative kernel and flagged the mismatch between the two computed curves. The new comparison uses the actual BK grid saturation scales, and the revised tail prescription enforces matching explicitly.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 and C++17 g++. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2211.07174
- https://arxiv.org/abs/2307.04185
- https://arxiv.org/abs/1105.1991
- https://arxiv.org/abs/1109.6293
- https://arxiv.org/abs/1108.1752
- https://arxiv.org/abs/1101.0715
- https://arxiv.org/abs/1508.04438
- https://arxiv.org/abs/1710.05698
- https://arxiv.org/abs/2510.08454
- https://arxiv.org/abs/2610.26004
