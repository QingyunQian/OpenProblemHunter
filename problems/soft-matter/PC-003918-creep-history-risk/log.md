# Research log for PC-3918

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The bearing strip allows the complete independent test law to be integrated. I added a large-size calculation to distinguish a persistent gain from a finite-size artifact.

## Verification

Checked the last avalanche censoring, exponential wait, compound Poisson inversion, two-bond gain and fourth-moment control for passing to the scaling limit.

## Scope

The construction uses a specified correlated threshold ensemble and global redistribution through rigid grips. It answers the model-choice question for this network. It makes no claim of a universal effect in spatially screened networks.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003918/)

- [Failure precursors](https://arxiv.org/abs/1909.11961)
- [Creep prediction features](https://arxiv.org/abs/2208.06923)

## Prior work on this problem

[#8155](https://github.com/OpenRSI-Foundation/physics-commons/issues/8155) tests features numerically on diamond fuse networks with finite avalanche ranges. I give a different spring geometry with an exact power-law window growing without bound, exact held-out risks, and an asymptotic gain formula.
