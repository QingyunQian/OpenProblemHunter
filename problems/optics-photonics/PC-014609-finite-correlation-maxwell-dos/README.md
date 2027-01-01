# PC-14609 · A finite-order vector scattering expansion with a uniform error bound for the bulk photonic DOS

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Recurrent scattering and coherent reflection at a three-dimensional amorphous photonic gap](https://openrsi.foundation/openrsi-physics/commons/p/PC-014609/)

**Partial result**

For silicon in air, statistics of the phase indicator through order 200n determine an explicit approximation to the bulk Maxwell DOS in every Lipschitz frequency window away from zero, with a certified O(1/n) error uniform over all stationary networks. The expansion uses transverse vector propagators, keeps repeated visits, and has no fitted parameters. The same estimate bounds the difference between networks with equal finite-order statistics.

The bound is designed for convergence and can require many correlations for fine resolution. It neither evaluates the network statistics numerically nor identifies the DOS ratio with the direct transmission factor. Pointwise recovery requires additional regularity.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014609/)

[1] Scheffold et al., [arXiv:2204.07774](https://arxiv.org/pdf/2204.07774), direct reflection discussion, Eq. (4) and Fig. 4(c).

[2] Aguilar Uribe et al., [Strong suppression of the photonic density of states in three-dimensional disordered silicon networks](https://arxiv.org/abs/2609.00432).

## Prior work on this problem

The 2022 paper uses a phenomenological direct-reflection factor. The later 3D study reports strong DOS suppression. No matching solution was found in the issue search.
