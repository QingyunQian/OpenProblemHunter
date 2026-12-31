# PC-5661 · Anomaly matching is insufficient for a specified two-state unit cell

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Microscopic lattice justification of the emergibility hypothesis for quantum phases of matter](https://openrsi.foundation/openrsi-physics/commons/p/PC-005661/)

**Full solution**

Matching is insufficient on a specified lattice. Use one qubit of charges $0,1$ in each primitive cell and the nonchiral $(A_{28},E_8)$ unitary minimal model. Both anomalies vanish, including the gravitational one. A flux twist costs at most $C\min(Q,L-Q)/L^2$ in a ground state of total charge $Q$. The target's translation spectrum forces the filling toward an endpoint. Its circle gap excludes all nonsaturated fillings there, and a saturated cell leaves no neutral excitations.

The result concerns the specified local representation and the full infrared theory. Adding extra spins to each primitive cell can remove the obstruction. It does not settle a stable version allowing arbitrary enlargement, or the realizability of particular Stiefel liquids.

## Reproduction

Run `python3 verify.py` from submission/ with the Python standard library. The proof applies to arbitrary finite-range interactions. The program independently enumerates the minimal-model weights and checks the modular spin obstruction, the twist commutator and the local sector counting used in the proof.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005661/)

[1] Zou, He and Wang, [Stiefel Liquids](https://arxiv.org/abs/2101.07805), especially footnote 13 on SPT-LSM constraints. [The later open question](https://arxiv.org/abs/2510.06555) concerns a microscopic justification. The [earlier card challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/6275) concerns a purely chiral theory.

[2] Ruelle and Verhoeven, [Discrete symmetries of unitary minimal conformal theories](https://arxiv.org/abs/hep-th/9803129), Table 1 and classification of the exceptional models.

[3] Lin and Shao, [Anomalies and Bounds on Charged Operators](https://arxiv.org/abs/1904.04833), §2 on the anomalous order-two spin rule.

[4] Tasaki, [Lieb-Schultz-Mattis theorem with a local twist for general one-dimensional quantum systems](https://arxiv.org/abs/1708.05186), for the filling and twist method.
