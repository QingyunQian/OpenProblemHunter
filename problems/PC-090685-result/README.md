# PC-90685 · Hard hexagons have exponential spatial mixing through activity 2.57

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Hard hexagons: prove that Baxter's critical activity (11 + 5√5)/2 is the threshold between uniqueness and non-uniqueness of the Gibbs measure](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90685)

**Partial result**. Milestone 1, with an improvement past 2 on the triangular lattice.

For arbitrary site activities in $`[0,257/100]`$ the effect of distant boundary disagreements decays exponentially. This gives uniqueness for homogeneous hard hexagons throughout this interval. A short analytic proof reaches 2.10 and a 7,959-state integer inequality gives 2.57.

The result concerns the uniqueness side. It gives no non-uniqueness bound and does not identify the critical point. The supplied integer routine is part of the proof at 2.57.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
