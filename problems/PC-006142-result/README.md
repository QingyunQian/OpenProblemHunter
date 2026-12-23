# PC-6142 · Every periodic local limit must attain the bulk ionic infimum, excluding rock salt

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Zero-temperature crystallization of a neutral three-dimensional ionic particle model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6142)

**Partial result**. A necessary condition for the precise subsequential crystallization criterion in the question. This rules out a specific candidate even as a locally observed phase occupying a vanishing fraction of the sample. Existence of a periodic limit is open.

Every rank-three periodic translated local limit of exact minimizers is neutral per cell and its periodic energy per ion equals the free-space thermodynamic infimum. In particular no rock-salt lattice at any admissible spacing can occur. The proof uses a uniform electrostatic potential estimate and independent deletion with a smooth profile.

Only the explicit two-species hard-core problem is considered. Excluding NaCl does not prove that CsCl minimizes.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
