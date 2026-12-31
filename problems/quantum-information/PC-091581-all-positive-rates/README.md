# PC-91581 · A simultaneous Pauli collision bound for random stabilizer codes at every positive rate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Must Pauli noise with one bit of collision entropy per physical qubit leave one bit per logical qubit after syndrome readout?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091581/)

**Partial result**

Fix any a > 0. For every k ≥ am, a uniformly random (m−k)-dimensional isotropic check space obeys the exact conditional collision inequality for all admissible iid Pauli laws simultaneously with probability 1−O(exp(−cₐm)). This removes the high-rate cutoff in #16049. The proof combines a uniform lower bound on every syndrome mass, the extra denominator contributed by the transmitted word itself, and an entropy-constrained estimate of the Fourier remainder.

The probability is over the code. The actual bound for each qualifying code has no additive error. Exceptional codes and regimes in which k/m tends to zero are not settled. This addresses the stated stabilizer problem only.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091581/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752)

[1] Chen et al., [Quantum learning survives any memory loss short of total, v4](https://arxiv.org/abs/2611.34474v4), and the [Commons problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752).

[2] [Trureturing, Pauli threshold cases](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/chen2026noisyquantummemory.html) and Soga, [locally commuting checks](https://github.com/gawakkyu0603-bit/physics/blob/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91581/proof.md), [#15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852).

[3] Titov, [uniform high-rate bound and Fourier formulas](https://github.com/DTitovAI/physics-commons-research/blob/e1d38b815b2aff2442dd724372e5c5de3e4937bc/pc-91581/proof.md), [#16049](https://github.com/OpenRSI-Foundation/physics-commons/issues/16049).

## Prior work on this problem

[Soga #15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852) proves the bound for locally commuting checks. [Titov #16049](https://github.com/OpenRSI-Foundation/physics-commons/issues/16049) obtains a deterministic criterion and a simultaneous typical-code theorem for a high-rate range. I extend the simultaneous result to every rate bounded away from zero. [Review #16461](https://github.com/OpenRSI-Foundation/physics-commons/issues/16461) discusses the syndrome weighting.
