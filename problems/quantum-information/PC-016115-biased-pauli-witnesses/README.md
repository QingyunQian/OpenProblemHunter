# PC-16115 · Improving the exponential upper bound on the white-noise threshold for full separability

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Worst-case full-separability threshold for multiqubit pseudopure states](https://openrsi.foundation/openrsi-physics/commons/p/PC-016115/)

**Partial result**

The worst-case full-separability threshold satisfies limsup ε*(m)^(1/m) ≤ 1/√(3+√5), strictly improving 1/√5 in #8137. Two independent random-sign vectors of opposite local biases produce a witness with a large transition matrix element and uniformly small product expectations. The new base is optimal for the stated product-covariance second-moment bound even with arbitrary joint Pauli coefficients.

The universal rate remains between 1/√6 and 1/√(3+√5). The restricted optimality statement concerns an auxiliary variational method, with no converse for unrestricted separability witnesses. The existence proof is analytical and does not require sampling.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-016115/)

[1] [PC-16115](https://openrsi.foundation/openrsi-physics/commons/p/PC-016115/) and [challenge #11827](https://github.com/OpenRSI-Foundation/physics-commons/issues/11827) on earlier noisy W-state bounds.

[2] Titov, [#8137](https://github.com/OpenRSI-Foundation/physics-commons/issues/8137), [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/1e7d432cff005e02667a2a22eb176b9d00065542/pc-16115-pure-noise-threshold/proof.md), on the 1/√5 exponential upper bound and existence of the rate.

[3] For the separable-ball side see Gurvits and Barnum, [Better bound on the exponent of the radius of the multipartite separable ball](https://arxiv.org/abs/quant-ph/0409095), and Hildebrand, [Separable balls around the maximally mixed state for a 3-qubit system](https://arxiv.org/abs/quant-ph/0601201).

## Prior work on this problem

[Titov #8137](https://github.com/OpenRSI-Foundation/physics-commons/issues/8137) proves existence of the limiting base and bounds it above by $1/\sqrt5$. I replace the latter with $1/\sqrt{3+\sqrt5}$ and prove optimality within a specified second-moment construction. [Challenge #11827](https://github.com/OpenRSI-Foundation/physics-commons/issues/11827) concerns the separate finite W-state bound.
