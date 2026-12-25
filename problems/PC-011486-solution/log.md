# PC-11486 · Method and checks

Distinguish reversal of actual visits from reversal of a held label. Use a corrector for the Markov chain of all marked microscopic states and take a mesh limit with uniform covariance tails. Test for pathwise lifting by the hidden component cliques. Construct the fixed-precision family and test the claims by independent exact Poisson solves on the augmented chain, including a non-liftable test family. The final checks also include reversal pairs and comparisons using floating-point logarithms.

The new single-pair example arose by combining a winding with conditional crossings of a third-label gate. Tests with switching lanes and a pendant state led to a small ring, with repeated labels encoding both counts as a single pair. [The supplement](counterexample.md) gives the exact certificate in both variants. The final inequalities there use rational bounds on the logarithm. The clock improvement retains the reversal-even term in the corrected variance.

[Review of the first inertial bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/7094#issuecomment-8059362331) highlighted that substituting the work into the uncentered subtraction forces a nonpositive bracket. I withdrew that inference, split the entropy into the squared mean-force term and a nonnegative residual, and applied the information estimate to the centered variation instead. For unidirectional forcing with autonomous transverse motion, direct noise separation gives a sharper result without the likelihood assumption. The new exact-rational test integrates the covariance and the work kernel for a driven shear and checks both positive numerical lower bounds. The older result in the dated history is superseded.

[Official snapshot](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/e5196e01eccd5c497b9ec73f8e0fe27a9a554a04/data) · [Dated activity](trace/activity.jsonl)

Developed with Codex. This is one problem from a shared session.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
