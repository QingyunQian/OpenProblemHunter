# PC-3407 · An exact synchronization drift and explicit mixing for a qudit and its quantum filter

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Invariant probability measures and mixing rates of nonlinear feedback-controlled stochastic master equations](https://openrsi.foundation/openrsi-physics/commons/p/PC-003407/)

**Full solution**

For efficient, equally strong monitoring of a complete traceless Hermitian frame, the overlap deficit of the plant and even a wrongly initialized quantum filter decays in mean at least as fast as exp(−4κt). I derive explicit exponential trace-cost Wasserstein bounds for their joint law in every finite dimension with arbitrary Lipschitz Hamiltonian feedback, and an exact tilted beta leakage law and passage integrals for general target rank.

These are sufficient hypotheses. The observer uses the correct model and actual record. No small-gain condition or extra unobserved transition floor is required. The mixing constants are conservative.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003407/)

- [Problem background on feedback control](https://arxiv.org/abs/2609.06111)

## Prior work on this problem

[#6079](https://github.com/OpenRSI-Foundation/physics-commons/issues/6079) treats efficient three-axis qubit state feedback. [#339](https://github.com/OpenRSI-Foundation/physics-commons/issues/339) includes joint mixing under other assumptions including a noise floor. My earlier [#1524](https://github.com/OpenRSI-Foundation/physics-commons/issues/1524) verifies scalar bounds. Here a record-coupled matrix identity controls the entire plant-filter pair, even for orthogonal initial states, with a projective heat-kernel bound and arbitrary subspace ranks.
