# PC-1939 · Geometry-conditioned complex power bounds with exact strict gaps in Maxwell stacks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Electromagnetic performance bounds incorporating minimum feature-size and connectivity constraints](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1939)

**Full solution**. A finite fabrication grid with two phases and support connectivity. The strict examples use exact continuous Maxwell propagation between planar interfaces.

Use a geometry-indexed sum of field moment cones and impose complex power constraints separately before summing. At normal incidence in a binary eight-cell stack the allowed reflected power is bounded by $`9/25`$, while even a width-compliant layout without the support rule attains $`225/289`$. A second stack isolates the effect of minimum width.

The construction emphasizes validity and strictness. The full disjunction can require exponentially many branches. Width and connectivity refer to the specified cell model, including the edge convention.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
