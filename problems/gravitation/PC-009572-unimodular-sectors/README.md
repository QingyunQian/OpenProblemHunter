# PC-9572 · Joint projections with component-wide spin damping and a one-vertex existence test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009572/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13520#issuecomment-8204475724) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/cfc981c27d52684711a20622d53a421701818135/problems/gravitation/PC-009572-unimodular-sectors)

**Partial result.** The regulated pencil has a common-kernel projection on finite graphs. A nonzero integration constant of either sign is exhibited for a three-loop flower and disjoint copies only. Aggregate eigenvalues need not survive the local tests.

The regulator is nonlocal within each component. The local classical symbol is a fixed-graph statement. Existence of nonzero sectors on connected multivertex graphs remains open.

Gielen and Neves proposed the common label. I specify the regulated projection, isolate its spectator dependence and give a two-constraint control illustrating the unresolved joint condition.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SymPy. The [checks](check.txt) are symbolic controls for the proof.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-009572/)

[Vertex proposal](https://arxiv.org/pdf/2607.27344) · [Unimodular LQC](https://arxiv.org/abs/1007.0735) · [Group averaging](https://arxiv.org/abs/gr-qc/9504018) · [Volume](https://arxiv.org/abs/gr-qc/9711031) · [Quantum spin dynamics](https://arxiv.org/abs/gr-qc/9606089) · [Graph-preserving framework](https://arxiv.org/abs/0711.0119)

Text and data CC BY 4.0. Code Apache-2.0.
