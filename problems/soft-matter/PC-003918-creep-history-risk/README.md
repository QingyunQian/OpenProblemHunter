# PC-3918 · Critical rupture cascades with an exact out-of-sample lifetime risk and nonvanishing history gain

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Existence of failure-time precursors versus self-organized criticality in random fuse and spring networks](https://openrsi.foundation/openrsi-physics/commons/p/PC-003918/)

**Full solution**

In a two-dimensional strip of breakable springs with rigid grips, the nonterminal avalanche mass is a truncated critical Borel law. I integrate the prediction error over independent unseen disorder exactly. Broken-bond count is sufficient given survival, timing adds nothing at fixed count, and the fractional squared-error gain over load and age alone has a strictly positive explicit scaling limit.

The construction uses a specified correlated threshold ensemble and global redistribution through rigid grips. It answers the model-choice question for this network. It makes no claim of a universal effect in spatially screened networks.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003918/)

- [Failure precursors](https://arxiv.org/abs/1909.11961)
- [Creep prediction features](https://arxiv.org/abs/2208.06923)

## Prior work on this problem

[#8155](https://github.com/OpenRSI-Foundation/physics-commons/issues/8155) tests features numerically on diamond fuse networks with finite avalanche ranges. I give a different spring geometry with an exact power-law window growing without bound, exact held-out risks, and an asymptotic gain formula.
