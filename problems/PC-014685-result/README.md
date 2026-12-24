# PC-14685 · Cubic site modes are the unique simultaneous minimizers and the interaction tensor recovers their graph

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Three-dimensional test of Piazza's entanglement-minimization criterion for localized modes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14685)

**Full solution**. Both parts for the periodic simple cubic spinless density interaction with nonzero uniform strength. The proof includes an explicit two-particle reconstruction and a rotated-mode entropy diagnostic.

The one-body commutant on the exterior square is exactly the site diagonal algebra. Hence all minimizing modes are its common eigenlines. Their pair energies recover adjacency, and a single two-mode rotation gives curvature 1 times the squared difference of two incident pair energies.

This is uniqueness of a common basis minimizing every test together. An individual mode and input can have many minimizers. The dimension statement uses the promised cubic family. It does not assign an intrinsic Euclidean dimension to every abstract graph.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
