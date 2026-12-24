# PC-11350 · An extruded frame isolates three-dimensional gauge order even with arbitrary transverse stabilizer layers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Spurious-free entropy partitions for three-dimensional stabilizer order](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11350)

**Full solution**. A generator-checkable three-dimensional class, including subsystem-symmetric decorations, and an entropy combination independent of those decorations.

The conditional mutual information of two separated sides of a thick square frame given the other two sides is exactly $`h\log p`$ for $`h`$ independent cubic gauge sectors, after arbitrary cell-local Clifford mixing with bounded-width transverse layers. Thickness need only exceed the transverse span.

A sufficient class as requested. This does not cover arbitrary stabilizer phases, arbitrary changes of cut, or general finite-depth circuits crossing cells. The invariant reads the three-dimensional gauge sector and intentionally ignores any independent layered order.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
