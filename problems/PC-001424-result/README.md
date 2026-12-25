# PC-1424 · An explicit open wedge of finite-query bound magic for unital qubit channels

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Finite-query bound magic from unital qubit channels](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1424)

**Full solution**. Prove exact equality between adaptive n-use and single-use fidelity on a relatively open set beyond a Clifford facet for every finite n.

Use the facet where the last Bloch column sums to one. About its barycenter, normalized Choi trace-norm radius $`1/[(1+\sqrt3)n6^n]`$ suffices on the exterior side. The key is that every stabilizer branch tying the face either prepares a fixed stabilizer or factors through a single channel use even after transverse perturbations.

The radius is sufficient and conservative. The assertion is pointwise in finite query count and does not assert an open set working for unbounded counts.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.


## Revision of 25 December 2026

The supplement derives the rigidity of tying branches and increases the guaranteed normalized Choi trace-norm radius by a factor of $`4^n`$.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
