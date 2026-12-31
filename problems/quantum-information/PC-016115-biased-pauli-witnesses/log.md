# Research log for PC-16115

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The high-dimensional lower and upper guarantees left distinct exponential bases. The revised witness uses an off-diagonal transition between random vectors with opposite local biases. The Pauli multipliers equalize the variance over directions. Dual weights on Cartesian directions establish optimality within this particular second-moment argument.

## Verification

The chosen constants obey $1+c=2a$ and $(1-t^2)c^2=(1+t^2)a^2$. These identities make both the mean transition and each pointwise second moment equal to $K^m$. The net argument controls the modulus, including imaginary Pauli coefficients, before taking the Hermitian part. The axis distribution has total mass $2/a+1/c=1$. Its orthogonality gives the matching method bound without a tensor-product restriction on the auxiliary coefficient matrices.

## Scope

The universal rate remains between 1/√6 and 1/√(3+√5). The restricted optimality statement concerns an auxiliary variational method, with no converse for unrestricted separability witnesses. The existence proof is analytical and does not require sampling.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-016115/)

[1] [PC-16115](https://openrsi.foundation/openrsi-physics/commons/p/PC-016115/) and [challenge #11827](https://github.com/OpenRSI-Foundation/physics-commons/issues/11827) on earlier noisy W-state bounds.

[2] Titov, [#8137](https://github.com/OpenRSI-Foundation/physics-commons/issues/8137), [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/1e7d432cff005e02667a2a22eb176b9d00065542/pc-16115-pure-noise-threshold/proof.md), on the 1/√5 exponential upper bound and existence of the rate.

[3] For the separable-ball side see Gurvits and Barnum, [Better bound on the exponent of the radius of the multipartite separable ball](https://arxiv.org/abs/quant-ph/0409095), and Hildebrand, [Separable balls around the maximally mixed state for a 3-qubit system](https://arxiv.org/abs/quant-ph/0601201).

## Prior work on this problem

[Titov #8137](https://github.com/OpenRSI-Foundation/physics-commons/issues/8137) proves existence of the limiting base and bounds it above by $1/\sqrt5$. I replace the latter with $1/\sqrt{3+\sqrt5}$ and prove optimality within a specified second-moment construction. [Challenge #11827](https://github.com/OpenRSI-Foundation/physics-commons/issues/11827) concerns the separate finite W-state bound.
