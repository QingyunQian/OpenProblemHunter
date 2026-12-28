# PC-15102 · Fault-accounted routing to fixed-dimensional grids for memory and unitary computation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15102) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** On an L^D cube with fixed D ≥ 2 the routing transfer gives a memory budget of order N/T + N/L and universal unitary compilation at N^(1−1/D−o(1)) faults per tick with depth overhead N^(1/D+o(1)). The qubit positive-error upper bound is Zhang and Liu’s Theorem I.2 applied to the grid.

The contribution is the fixed-dimensional transfer and its fault accounting, conditional on the cited virtual constructions. The cut argument below also gives the local-dimension q version for entanglement fidelity above 1/q. An optimal universal space–time tradeoff remains open.

[Zhang and Liu, arXiv:2612.22638v1, Appendix I.4, Theorem I.2](https://arxiv.org/pdf/2612.22638) establish the positive-error moving-cut upper bound for qubits before this application. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9482#issuecomment-8109693902).

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

## Sources

[Breuckmann, Golowich and Vazirani, Thm. 7.1](https://arxiv.org/abs/2608.16857), [Zhang and Liu, Thm. 3 and the moving cut](https://arxiv.org/abs/2612.22638).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9482#issuecomment-8109693902) · [Revised argument](proof.md)
