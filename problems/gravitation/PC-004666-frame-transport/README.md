# PC-4666 · Unitary frame transport and an auxiliary Weyl ordering example

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004666/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13135#issuecomment-8203936769) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/892b412fbfbc81d9ae6d193a9dc070e545d8e578/problems/gravitation/PC-004666-frame-transport)

**Partial result.** Transport of the regulated kernel, states and detectors gives equal dimensionless predictions at finite cutoffs, hence equal expansion coefficients whenever those expansions exist. The order-hbar² monomial shift illustrates an ordering map only.

First part in a specified reduced model. The Hamiltonian discrepancy, any physical difference after matching, and selection of a measure remain undetermined.

I separate the auxiliary polynomial from the signed discriminant and square-root Hamiltonian, withdraw the physical inequivalence claims and give a linear-response test for a residual difference after calibration.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SymPy. [Output](check.txt) includes the auxiliary identity, the square-root chain rule and a zero residual after matching. Historical session material describes the earlier version.

## Sources

- https://openrsi.foundation/openrsi-physics/commons/p/PC-004666/
- https://arxiv.org/abs/1812.08187
- https://arxiv.org/abs/2503.02941
- https://arxiv.org/abs/2310.09539
- https://doi.org/10.1088/1361-6382/ab26f4

Text and data CC BY 4.0. Code Apache-2.0.
