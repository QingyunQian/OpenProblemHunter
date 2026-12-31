# Research log for PC-91581

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

A lower bound on every syndrome mass controls the reciprocal. Keeping the current word separate produces a negative correction when the rate is small. For larger rates the relevant comparison involves two constrained type exponents. Near an axis the pointwise ratio and a convex decomposition take over.

## Verification

In the normalized collision sum a repeated word contributes $2^m p_e^2/Q_{s(e)}$. Grouping the other words by their nonzero difference gives (1). The radical of the syndrome kernel is the check space, which accounts for the extra term in the second moment of the omitted-word estimate. I checked the two entropy constraints on the ordered four-vector, the three overlapping intervals in §4, the factor $2\kappa$ in the convolution, and the use of convexity only after taking a common event for all laws.

## Scope

The probability is over the code. The actual bound for each qualifying code has no additive error. Exceptional codes and regimes in which k/m tends to zero are not settled. This addresses the stated stabilizer problem only.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091581/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752)

[1] Chen et al., [Quantum learning survives any memory loss short of total, v4](https://arxiv.org/abs/2611.34474v4), and the [Commons problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752).

[2] [Trureturing, Pauli threshold cases](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/chen2026noisyquantummemory.html) and Soga, [locally commuting checks](https://github.com/gawakkyu0603-bit/physics/blob/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91581/proof.md), [#15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852).

[3] Titov, [uniform high-rate bound and Fourier formulas](https://github.com/DTitovAI/physics-commons-research/blob/e1d38b815b2aff2442dd724372e5c5de3e4937bc/pc-91581/proof.md), [#16049](https://github.com/OpenRSI-Foundation/physics-commons/issues/16049).

## Prior work on this problem

[Soga #15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852) proves the bound for locally commuting checks. [Titov #16049](https://github.com/OpenRSI-Foundation/physics-commons/issues/16049) obtains a deterministic criterion and a simultaneous typical-code theorem for a high-rate range. I extend the simultaneous result to every rate bounded away from zero. [Review #16461](https://github.com/OpenRSI-Foundation/physics-commons/issues/16461) discusses the syndrome weighting.
