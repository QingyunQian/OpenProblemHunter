# PC-8903 · Private capacity strictly exceeds quantum capacity for the dephrasure channel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separation of unassisted private and quantum capacity for dephrasure](https://openrsi.foundation/openrsi-physics/commons/p/PC-008903/)

**Full solution**

Yes. For every fixed phase-flip probability 0 < p < 1/2 and all sufficiently small positive erasure probabilities q, P(N) > Q(N). The previously certified two-use ensemble at p = q = 1/8 also gives a separation exceeding 1.7 × 10⁻⁷ bits per use. The new converse bounds every block’s coherent information per use by the private information of a single binary phase ensemble optimized over its radius.

The two-use achievability and its small-erasure asymptotics are due to the earlier #2794. The new result is an upper bound on regularized quantum capacity sharp enough to separate the rates. It uses the dephasing integral in #39 and the complement comparison in #1753. The existence proof is analytic. The concrete point also has a prior pinned certificate in #2794.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The existence argument is analytic. The [supplementary rational check](verify.py) verifies the explicit example.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008903/)

[1] Leditzky, Leung and Smith, [Dephrasure channel and superadditivity of coherent information](https://arxiv.org/pdf/1806.08327v3), especially the capacity definitions and single-letter separation. See also Wu, Ma and Fullwood, [On small perturbations of coherent information](https://arxiv.org/pdf/2507.16920), Proposition 4 and its dephrasure application.

[2] Devetak, [The private classical capacity and quantum capacity of a quantum channel](https://arxiv.org/pdf/quant-ph/0304127), for the unassisted regularized formulas.

[3] Danilo Hernandez, [#39 on PC-306](https://github.com/OpenRSI-Foundation/physics-commons/issues/39), [fixed proof, Step 1](https://github.com/unbowedgod/openrsi-physics-submissions/blob/e3c86b3de2366944c34cc3cb9d979ede8cec0b26/PC-306/submission/proof.md), and Hirche and Tomamichel, [Quantum Rényi and f-divergences from integral representations](https://arxiv.org/pdf/2306.12343), Corollary 2.3.

[4] DelicateNorman, [review #1753 of #39](https://github.com/OpenRSI-Foundation/physics-commons/issues/1753), for purity on the complementary channels, the private-capacity positivity threshold and the earlier linear upper bound.

[5] [#2794 on PC-8901](https://github.com/OpenRSI-Foundation/physics-commons/issues/2794), [pinned proof, Theorems 2 and 3](https://github.com/QingyunQian/OpenProblemHunter/blob/68b7213de71d0ebc9c84aeb5a7b3c8d59a9951ce/problems/PC-008901-dephrasure-private-superadditivity/proof.md) and [prior interval certificate, primary witness](https://github.com/QingyunQian/OpenProblemHunter/blob/68b7213de71d0ebc9c84aeb5a7b3c8d59a9951ce/problems/PC-008901-dephrasure-private-superadditivity/verification_output.txt), for the two-use private ensemble and its asymptotics.

[6] [#7874 on PC-8902](https://github.com/OpenRSI-Foundation/physics-commons/issues/7874) and [Exact one-use private information of the dephrasure channel](https://github.com/LUOLINGc325/EDGE-Public/blob/2de57b49d85a44bc9cac2b7862f3c6e44b249e17/papers/dephrasure-private-information-geometry/paper.md) concern optimization over one-use ensembles. The bound in (1) does not require those optimality results.

## Prior work on this problem

Related results on different questions are [#39](https://github.com/OpenRSI-Foundation/physics-commons/issues/39) and [#1753](https://github.com/OpenRSI-Foundation/physics-commons/issues/1753) for the positivity threshold and a linear upper bound, [#2794](https://github.com/OpenRSI-Foundation/physics-commons/issues/2794) for the private encoder, and [#7874](https://github.com/OpenRSI-Foundation/physics-commons/issues/7874) on the one-use optimum. The new all-block nonlinear converse establishes the strict capacity separation.
