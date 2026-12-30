# PC-16220 · Finite-edge holonomy closure on intervals of nonzero expansion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-016220/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13189#issuecomment-8205210535) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/742804f4b21ad992f095488dc696275cc28d233f/problems/gravitation/PC-016220-finite-edge)

**Partial result.** Fixed-coefficient perturbation theory gives a branchwise algebraic construction on regular intervals. The scalar reduction in branch 1 generically develops a divergent solution at a simple bounce even when the kinetic prefactor remains finite.

Only local results with nonzero expansion and nonsingular reductions are claimed. All spectral transfer statements require both endpoints and the whole intervening path in one regular interval. No through-bounce evolution follows.

The reviewer identified the pole in the scalar counterterms and gave the massless indicial exponent. I restrict the closure and derive the two local branches, including the resonant case by reduction of order.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SymPy. The [tests](check.txt) concern algebraic identities at regular arguments and the indicial equation. They cannot establish regular crossing.

## Sources

- https://openrsi.foundation/openrsi-physics/commons/p/PC-016220/
- https://arxiv.org/abs/2409.06441
- https://arxiv.org/abs/2506.14308
- https://arxiv.org/abs/1809.04465
- https://arxiv.org/abs/1111.3535
- https://arxiv.org/abs/1206.6736

Text and data CC BY 4.0. Code Apache-2.0.
