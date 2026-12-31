# Research log for PC-8724

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The proof uses the weighted method of Appendix A of Bhalerao et al. with different weights for the single-flip and double-flip directions. It verifies a uniform inequality over the full Bloch simplex, then transfers this to every block length. The endpoint is compared with both previous sufficient conditions.

## Verification

The joint XZ error probability contributes to both the Bloch multipliers and the complementary Pauli weights. At the upper corner the sum of the nonidentity probabilities is 0.055216. The two linear margins in the homogenized quadratic are 0.00643225 and 0.00130624, and all remaining nonzero coefficients are positive. The tensor comparison uses positive conditional operators and the entropy transfer repeats a fixed joint input, keeping continuity costs sublinear in the repetition count.

## Scope

Appendix A of Bhalerao et al. [1] proves the hashing rate at total Pauli error at most 0.0444 and in a region near dephasing. The new independent-error rectangle reaches total error 0.055216 at its corner. The proof uses their weighted criterion with a new two-variable rational certificate. The earlier #3258 and #3299 concern high-noise constructions and a one-use calculation. Ahmed et al. [4] determine the positivity threshold.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008724/)

[1] Bhalerao, Lami, Leditzky, Leung, Mele, Smith and Tomamichel, [Single-letter quantum capacity of low-noise channels](https://arxiv.org/pdf/2612.22841), Theorems 1 and 2, §IV including Lemmas 6–9 and equations (36)–(40), (54)–(65), and especially Appendix A, equations (A1)–(A12), Lemma 18.

[2] [PC-8724](https://openrsi.foundation/openrsi-physics/commons/p/PC-008724/), Xiao Huang, [#3258](https://github.com/OpenRSI-Foundation/physics-commons/issues/3258), and Xinglang Zhang and Zhiqing Cui, [review #3299](https://github.com/OpenRSI-Foundation/physics-commons/issues/3299).

[3] Devetak, [The private classical capacity and quantum capacity of a quantum channel](https://arxiv.org/pdf/quant-ph/0304127), for the regularized coherent-information formula.

[4] Ahmed et al., [Quantum capacity of qubit channels in Gaussian-land](https://arxiv.org/pdf/2612.35474), for the positive-capacity threshold of the independent XZ family.

[5] [#3647, general Pauli problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647), [#4332, one-use optimization](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332) and Xiao Huang, [#4014, thermal attenuators](https://github.com/OpenRSI-Foundation/physics-commons/issues/4014), for related regimes.

## Prior work on this problem

[Xiao Huang #3258](https://github.com/OpenRSI-Foundation/physics-commons/issues/3258) gives high-error constructions. [Review #3299](https://github.com/OpenRSI-Foundation/physics-commons/issues/3299) includes the one-use optimization. [Bhalerao et al., Appendix A](https://arxiv.org/pdf/2612.22841) supply the weighted comparison and two sufficient regions. This certificate extends the exact all-block rate beyond both regions for independent X and Z errors.
