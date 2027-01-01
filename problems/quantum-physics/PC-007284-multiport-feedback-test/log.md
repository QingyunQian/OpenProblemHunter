# Research log for PC-7284

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Built a common word test for two physical feedback architectures and checked it with an explicit plant whose open noise commutant is scalar.

## Verification

Checked the order of the series product, the real displacement sign, nonzero cross-port response before wiring, cancellation of both plant Hamiltonian terms, and the distinction between a tensor algebra and a subspace.

## Scope

The hardware and input-output conventions are fixed in the paper. MF is ideal instantaneous current feedback, CF uses finite cascaded field contacts with scalar passive scattering. No universality over controller architectures or claim for unbounded oscillators.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007284/)

- [Yamamoto, linear benchmark](https://harvest.aps.org/v2/journals/articles/10.1103/PhysRevX.4.041029/fulltext)
- [Ticozzi and Viola, subsystem control](https://arxiv.org/abs/0705.1372)
- [Finite-level structural conditions](https://borowiecki.dev/pdf/2610.30616)
- [Linear feedback realization](https://arxiv.org/abs/2604.24243)

## Prior work on this problem

[#7461](https://github.com/OpenRSI-Foundation/physics-commons/issues/7461) includes single-port direct feedback and several coherent architectures. I give a constrained multiport synthesis test, a necessary coherent evasion test and a joint example with the very same open plant. The single-channel qualification raised in [#10778](https://github.com/OpenRSI-Foundation/physics-commons/issues/10778) is respected.

## Revision · 2027-01-01 06:05:31 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17775#issuecomment-8273405041)

Allowed nonunital matrix-unit embeddings, proved the strict operator criterion on a corner, and fixed a single statistical visibility test including the direct-sum counterexample. Clarified prior controller-free wiring and finite hardware scope.

Existential criteria for finite-level plants with specified instantaneous homodyne gains or fixed finite coherent network and controller dimension. The unrestricted controller problem and nonlinear bosonic plants, including Kerr cavities, are open.
