# Research log for PC-91581

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The local directions are incompatible with local commutation. The proof retains each actual syndrome denominator. The only possible positive nontrivial reciprocal coefficient is paired with a coefficient of opposite sign using an even-subset comparison. A singular noise example and rational coset checks test the boundary behavior.

## Verification

Ordered pairs with difference in the stabilizer give the one-site factors B. The reciprocal Fourier coefficient order has the opposite sign to the attenuation-product order. Complementation preserves the even proper subsets. The number of unpaired signs in the sign lemma is even, so the compared binomial indices have matching integrality. Each missing-syndrome contribution extends continuously. A second check grouped actual error strings by cosets and syndrome at lengths four and six, without using Fourier expansion.

## Scope

The common-axis condition is on the physical code in the given noise axes. Arbitrary independent local changes of axes can change the iid channel. No conclusion for every stabilizer is claimed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091581/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752)

[1] Chen et al., [Quantum learning survives any memory loss short of total](https://arxiv.org/abs/2611.34474), for the conjecture motivating the problem.

[2] Trureturing, [Noise threshold for learning with quantum memory](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/chen2026noisyquantummemory.html), sections on independent and correlated Pauli errors and on one Pauli direction.

[3] [Problem proposal #15752](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752), [#15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852), [#16049](https://github.com/OpenRSI-Foundation/physics-commons/issues/16049) and [#17011](https://github.com/OpenRSI-Foundation/physics-commons/issues/17011), for earlier scope and comparison.

## Prior work on this problem

[Soga #15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852) treats locally commuting checks. [Titov #16049](https://github.com/OpenRSI-Foundation/physics-commons/issues/16049) and [Qian #17011](https://github.com/OpenRSI-Foundation/physics-commons/issues/17011) obtain sufficient conditions and typical-code results. The spectral product inequalities in [2] treat a class of noise laws for general codes. Here every active site has two distinct check directions and all admissible iid noise laws are allowed. [Review #16461](https://github.com/OpenRSI-Foundation/physics-commons/issues/16461) discusses the syndrome denominator. Reference [2] uses the same exceptional attenuation triple up to permutation in a comparison example and supplies related Fourier methods. The new argument proves the bound for the specified two-check family.
