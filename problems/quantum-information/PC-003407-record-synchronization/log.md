# Research log for PC-3407

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The initial metric proposal was replaced by a record-coupled overlap theorem. The resulting pure-state mixing argument also covers arbitrary initial filter mismatch.

## Verification

Checked the observer innovation sign, the overlap drift on the diagonal, the tangent variance, the uniform heat-kernel bound and the cancellation at each endpoint of the passage integrals.

## Scope

These are sufficient hypotheses. The observer uses the correct model and actual record. No small-gain condition or extra unobserved transition floor is required. The mixing constants are conservative.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003407/)

- [Problem background on feedback control](https://arxiv.org/abs/2609.06111)

## Prior work on this problem

[#6079](https://github.com/OpenRSI-Foundation/physics-commons/issues/6079) treats efficient three-axis qubit state feedback. [#339](https://github.com/OpenRSI-Foundation/physics-commons/issues/339) includes joint mixing under other assumptions including a noise floor. My earlier [#1524](https://github.com/OpenRSI-Foundation/physics-commons/issues/1524) verifies scalar bounds. Here a record-coupled matrix identity controls the entire plant-filter pair, even for orthogonal initial states, with a projective heat-kernel bound and arbitrary subspace ranks.
