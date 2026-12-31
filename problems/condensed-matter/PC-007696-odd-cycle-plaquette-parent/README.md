# PC-7696 · A torus ground-sector obstruction for a gapped plaquette PEPS

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Gapped paths from two-dimensional PEPS parents with gappable boundaries to string-net fixed points](https://openrsi.foundation/openrsi-physics/commons/p/PC-007696/)

**Full solution**

No for the size-uniform path asked for. A Wen plaquette parent with two torus ground states at every size has a gappable boundary and toric-code local order. Its exact PEPS uses one binary virtual choice per plaquette. A Levin–Wen model specified solely by a unitary fusion category has torus rank equal to the rank of its Drinfeld center, which cannot be two. Continuous uniformly gapped paths preserve this rank.

This is a global finite-size obstruction from electric–magnetic permutation around a period. The example includes a square macrocell implementation for all sizes, so fixed blocking does not remove it. On a simply connected plane the model is locally toric code. No obstruction to planar bulk equivalence, or to a string-net target supplemented with an independent defect line, is claimed.

## Reproduction

From submission/ run `python3 verify.py`. It uses exact binary Pauli arithmetic on two families of tori and enumerates the local virtual choices on one plaquette. The proof treats all sufficiently large sizes.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007696/)

[1] The parity dependence of the Wen plaquette model is known. See [Majorana Edge States for Z₂ Topological Orders](https://arxiv.org/abs/1209.5460) and [the odd-lattice logical strings](https://arxiv.org/abs/0905.1156). The rank calculation and the parent construction used here are given explicitly below.

[2] Kirillov, [String-net model of Turaev-Viro invariants](https://arxiv.org/abs/1106.6033), and Balsam, [Turaev-Viro invariants as an extended TQFT III](https://arxiv.org/abs/1012.0560), on the closed-surface state space.

[3] Davydov, Müger, Nikshych and Ostrik, [The Witt group of non-degenerate braided fusion categories](https://arxiv.org/abs/1009.2117), §4 on Lagrangian algebras and centers.

[4] [Classifying 2D topological phases](https://arxiv.org/abs/2405.17379) for the related question about bulk state equivalence.
