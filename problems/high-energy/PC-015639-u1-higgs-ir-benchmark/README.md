# PC-15639 · Finite-volume sensitivity of the weak-transition U(1) Higgs comparison

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015639/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13543#issuecomment-8231300325) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/fd37f524df522115d209e234282dce77ec093e3d/problems/high-energy/PC-015639-u1-higgs-ir-benchmark)

**Partial result.** The x=0.14, βG=3 cube gives jump 0.252737(6070) and critical y 0.035130(824). Its physical side is only 8. At βG=2, consecutive inverse-volume fits at the same x give jumps 0.1588 and 0.1189. The reported −1.2% and −12.3% weak-transition errors are withdrawn.

A finite-volume audit of the supplied 3D U(1) Higgs data. No converged infinite-volume or continuum accuracy, isolated magnetic contribution, or ordering of weak-transition perturbative errors is inferred.

The full historical calculation is retained at the previous link. This replacement includes the omitted βG=3 datum, quantifies extrapolation sensitivity and removes conclusions that used the two weak-transition percentages.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B volume.py using the standard library. Compare [the complete table](volume.txt), including p=4 and the mass parameter. The code reads verify_all.py without executing it. Its earlier pass messages and continuum interpretations are superseded.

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
