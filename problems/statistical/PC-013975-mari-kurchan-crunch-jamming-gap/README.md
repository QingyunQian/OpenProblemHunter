# PC-13975 · Matched FIRE and LBFGS cutoff controls in a finite crunch experiment

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013975/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13400#issuecomment-8232830458) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/01c176ddb0c8a224092b9e8eb7ef2386c6754fcf/problems/statistical/PC-013975-mari-kurchan-crunch-jamming-gap)

**Partial result.** For ten paired 64-particle samples, replacing the wide cutoff by the empirical 2d cutoff removes 77.79% of the mean gap to ED with FIRE and 67.48% with LBFGS. The respective remaining gaps are 0.132 and 0.261.

Finite d=3 experiment with a logarithmic barrier. The optimizer and cutoff jointly affect this comparison. No large-d limit or identification of the algorithms follows.

I withdraw the untraceable table and its removal fraction. The reviewer suggested the matched FIRE comparison. Every fraction below is recomputed from the same ten initial configurations.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 matched.py with g++ and the Python dependencies of verify_all.py. Compare [all ten pairs and leave-one-out checks](matched.txt). The older verification_output.txt has different controls.

## Sources

- https://arxiv.org/abs/2304.11100
- https://arxiv.org/abs/2410.05784
- https://arxiv.org/abs/2009.00492
- https://arxiv.org/abs/2201.07629
- https://arxiv.org/abs/1912.05697
- https://arxiv.org/abs/1111.7225
