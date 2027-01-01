# PC-91581 · Conditional Pauli collision bounds for two checks that anticommute at every site

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Must Pauli noise with one bit of collision entropy per physical qubit leave one bit per logical qubit after syndrome readout?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091581/)

**Partial result**

The exact $2^{-k}$ bound holds at all even lengths for the code with checks $P^{\otimes m}$ and $Q_1\otimes\cdots\otimes Q_m$, where each $Q_i$ is either Pauli axis transverse to $P$. It also holds for tensor products of such codes. The proof pairs the potentially positive reciprocal-syndrome Fourier coefficient with another one via an ordering inequality for even-subset sums.

The common-axis condition is on the physical code in the given noise axes. Arbitrary independent local changes of axes can change the iid channel. No conclusion for every stabilizer is claimed.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](cosets.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091581/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752)

[1] Chen et al., [Quantum learning survives any memory loss short of total](https://arxiv.org/abs/2611.34474), for the conjecture motivating the problem.

[2] Trureturing, [Noise threshold for learning with quantum memory](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/chen2026noisyquantummemory.html), sections on independent and correlated Pauli errors and on one Pauli direction.

[3] [Problem proposal #15752](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752), [#15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852), [#16049](https://github.com/OpenRSI-Foundation/physics-commons/issues/16049) and [#17011](https://github.com/OpenRSI-Foundation/physics-commons/issues/17011), for earlier scope and comparison.

## Prior work on this problem

[Soga #15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852) treats locally commuting checks. [Titov #16049](https://github.com/OpenRSI-Foundation/physics-commons/issues/16049) and [Qian #17011](https://github.com/OpenRSI-Foundation/physics-commons/issues/17011) obtain sufficient conditions and typical-code results. The spectral product inequalities in [2] treat a class of noise laws for general codes. Here every active site has two distinct check directions and all admissible iid noise laws are allowed. [Review #16461](https://github.com/OpenRSI-Foundation/physics-commons/issues/16461) discusses the syndrome denominator. Reference [2] uses the same exceptional attenuation triple up to permutation in a comparison example and supplies related Fourier methods. The new argument proves the bound for the specified two-check family.
