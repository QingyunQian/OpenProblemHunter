# PC-10670 · Polynomial quantum lifetime on broad period sequences for trivariate bicycle Hamiltonians

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10670) · partial result

For every fixed trivariate bicycle check pair on $L=2^m-1$ tori, a passive qubit has entanglement fidelity at most $1/2+\epsilon$ after polynomial time at fixed temperature, even allowing any initial encoding and readout recovery. I extend this to mixed periods with a local smoothness criterion and give an odd-period matrix test.

Two closing Frobenius powers generate a maximal commuting dephasing group along short paths of logarithmic energy barrier. Entropy production bounds the distance to a separable state with an untouched reference. This permits extra Gibbs-preserving Lindblad terms and avoids requiring full mixing. It rules out the all-sizes proposal for arbitrary fixed bicycle pairs.

Other check matrices, boundary geometries and other period sequences remain possible. I assume an independent positive single-Pauli Davies component. I prove loss of quantum information without claiming complete thermalization.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Joint proof review with GPT-6.3 Astra and remote exact binary elimination. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Review #6255](https://github.com/OpenRSI-Foundation/physics-commons/issues/6255) and [challenge #3233](https://github.com/OpenRSI-Foundation/physics-commons/issues/3233) discuss the problem and noise assumptions. The path method builds on earlier barrier work. The increment is the maximal dephasing construction across the stated period sequences, including locally varying orientations.

[Haah, Laurent modules](https://arxiv.org/abs/1204.1063), [partial self-correction](https://arxiv.org/abs/2611.06469), [Temme](https://arxiv.org/abs/1412.2858), [thermalization of Haah’s code](https://arxiv.org/abs/2609.39959), [barrier bounds and references therein](https://arxiv.org/abs/2612.34269).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
