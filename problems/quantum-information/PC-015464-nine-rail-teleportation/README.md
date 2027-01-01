# PC-15464 · Teleportation of two ternary photon degrees of freedom with seven auxiliary photons

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Joint teleportation of several high-dimensional degrees of freedom of one photon](https://openrsi.foundation/openrsi-physics/commons/p/PC-015464/)

**Partial result**

For two ternary degrees of freedom of one photon, I obtain a conditional teleportation probability $2/81$ with seven offline auxiliary photons. More generally the probability is $2/d^2$ for odd $d\ge5$. Within the specified auxiliary subspace the conditional Choi fidelity is exactly the resource fidelity. A 90-state test includes entanglement across the degrees of freedom and handles state-dependent success.

All probabilities are ideal predictions conditional on the specified resource. The reduction of auxiliary photon count refers to the destructive passive analyzer. Preparing the resource, controlling photon indistinguishability and demonstrating the channel in the laboratory remain open.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015464/)

[1] Erhard, Krenn and Zeilinger, [Advances in high-dimensional quantum entanglement](https://arxiv.org/abs/1911.10006).

[2] Wang et al., [Quantum teleportation of multiple properties of a single quantum particle](https://arxiv.org/abs/1409.7769).

[3] Luo et al., [Quantum teleportation in high dimensions](https://arxiv.org/abs/1906.09697).

[4] Üstün et al., [Fusion for High-Dimensional Linear Optical Quantum Computing with Improved Success Probability](https://arxiv.org/abs/2505.16816), §III.

[5] [Limits on Linear-Optical Qudit Fusion with Minimal Ancillas](https://arxiv.org/abs/2612.43102), especially the conclusion.

## Prior work on this problem

Earlier experiments cover two binary degrees of freedom or a single qutrit [1–3]. I build on the fusion design [4, §III]. Its odd embedding uses eight auxiliary photons for probability $1/45$ at nine. Using a symmetric matrix with zero diagonal gives the stated probability with a different seven-photon resource. No earlier Commons answer was located.
