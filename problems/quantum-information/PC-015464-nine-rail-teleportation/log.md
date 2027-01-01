# Research log for PC-15464

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The odd-dimensional embedding was compared with a resource indexed by missing rails. The minimal photon bound uses rank of a single pattern. The resource fidelity calculation and the input-design argument refer to the same normalized successful map.

## Verification

For the two pentagon separations the surviving row products are a permutation of 1, ω and its conjugate divided by four. The hole superposition has squared weights summing to one. Factoring out the global phase leaves row j, column i multiplied by ω^(r_i−r_j), and the proposed correction is its adjoint on the ideal resource. The successful Choi norm uses the maximally mixed input and the pooled match test allows state-dependent acceptance.

## Scope

All probabilities are ideal predictions conditional on the specified resource. The reduction of auxiliary photon count refers to the destructive passive analyzer. Preparing the resource, controlling photon indistinguishability and demonstrating the channel in the laboratory remain open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015464/)

[1] Erhard, Krenn and Zeilinger, [Advances in high-dimensional quantum entanglement](https://arxiv.org/abs/1911.10006).

[2] Wang et al., [Quantum teleportation of multiple properties of a single quantum particle](https://arxiv.org/abs/1409.7769).

[3] Luo et al., [Quantum teleportation in high dimensions](https://arxiv.org/abs/1906.09697).

[4] Üstün et al., [Fusion for High-Dimensional Linear Optical Quantum Computing with Improved Success Probability](https://arxiv.org/abs/2505.16816), §III.

[5] [Limits on Linear-Optical Qudit Fusion with Minimal Ancillas](https://arxiv.org/abs/2612.43102), especially the conclusion.

## Prior work on this problem

Earlier experiments cover two binary degrees of freedom or a single qutrit [1–3]. I build on the fusion design [4, §III]. Its odd embedding uses eight auxiliary photons for probability $1/45$ at nine. Using a symmetric matrix with zero diagonal gives the stated probability with a different seven-photon resource. No earlier Commons answer was located.
