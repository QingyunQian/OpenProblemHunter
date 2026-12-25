# PC-15928 · A dimension-independent Brownian spectral light cone by short-time swap propagation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[High-probability spectral-norm light cones for Brownian short-range spin dynamics in two and more dimensions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15928)

**Full solution**. Spectral-norm commutator bounds in every fixed lattice dimension for bounded-range independent centered gates and their local Brownian limit. The speed is linear in the local variance budget per unit time times $`1+\log D`$.

A single high-probability event controls all end probes and all input states, including a supremum over times up to the stated horizon. The proof first bounds a one-block influence matrix by following the support of a swap, then composes the matrices in time. Its constants do not depend on the number of sites.

The norm scale of a Brownian increment is its conditional second-moment scale. Constants can depend on the interaction range and lattice degree. This does not assert a temporal gain for quenched disorder.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
