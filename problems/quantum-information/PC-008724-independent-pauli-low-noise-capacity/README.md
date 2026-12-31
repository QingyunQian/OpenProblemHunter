# PC-8724 · Exact unassisted capacity for independent X and Z errors through 2.8 percent on each axis

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Unassisted quantum capacity of the equal-rate XZ Pauli channel](https://openrsi.foundation/openrsi-physics/commons/p/PC-008724/)

**Partial result**

For every 0 < p ≤ 7/250 the unassisted capacity is exactly 1 − 2 h₂(p) bits per use. More generally, for unequal independent error probabilities pₓ,p_z ≤ 7/250 the exact answer is 1 − h₂(pₓ) − h₂(p_z). The coherent information is additive on arbitrary finite products of channels from the rectangle. The proof uses a directional quadratic comparison and a rational inequality on a two-dimensional simplex.

Appendix A of Bhalerao et al. [1] proves the hashing rate at total Pauli error at most 0.0444 and in a region near dephasing. The new independent-error rectangle reaches total error 0.055216 at its corner. The proof uses their weighted criterion with a new two-variable rational certificate. The earlier #3258 and #3299 concern high-noise constructions and a one-use calculation. Ahmed et al. [4] determine the positivity threshold.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008724/)

[1] Bhalerao, Lami, Leditzky, Leung, Mele, Smith and Tomamichel, [Single-letter quantum capacity of low-noise channels](https://arxiv.org/pdf/2612.22841), Theorems 1 and 2, §IV including Lemmas 6–9 and equations (36)–(40), (54)–(65), and especially Appendix A, equations (A1)–(A12), Lemma 18.

[2] [PC-8724](https://openrsi.foundation/openrsi-physics/commons/p/PC-008724/), Xiao Huang, [#3258](https://github.com/OpenRSI-Foundation/physics-commons/issues/3258), and Xinglang Zhang and Zhiqing Cui, [review #3299](https://github.com/OpenRSI-Foundation/physics-commons/issues/3299).

[3] Devetak, [The private classical capacity and quantum capacity of a quantum channel](https://arxiv.org/pdf/quant-ph/0304127), for the regularized coherent-information formula.

[4] Ahmed et al., [Quantum capacity of qubit channels in Gaussian-land](https://arxiv.org/pdf/2612.35474), for the positive-capacity threshold of the independent XZ family.

[5] [#3647, general Pauli problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647), [#4332, one-use optimization](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332) and Xiao Huang, [#4014, thermal attenuators](https://github.com/OpenRSI-Foundation/physics-commons/issues/4014), for related regimes.

## Prior work on this problem

[Xiao Huang #3258](https://github.com/OpenRSI-Foundation/physics-commons/issues/3258) gives high-error constructions. [Review #3299](https://github.com/OpenRSI-Foundation/physics-commons/issues/3299) includes the one-use optimization. [Bhalerao et al., Appendix A](https://arxiv.org/pdf/2612.22841) supply the weighted comparison and two sufficient regions. This certificate extends the exact all-block rate beyond both regions for independent X and Z errors.
