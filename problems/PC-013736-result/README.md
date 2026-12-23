# PC-13736 · A percolation bound for quantum conditional information across sharp bubble walls

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Mixed-state phase equivalence along paths with three bounded decay lengths](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13736)

**Partial result**. Spatial equivalence for endpoints obtained by sufficiently noisy local readout of arbitrary finitely dependent quantum states, including bounded-depth channel outputs. No compatibility of the two input preparations or of their gates at the wall is required.

The conditional mutual information between arbitrary separated sets is at most twice the log dimension of one endpoint times the probability that the conditioning sites connect the endpoints in independent site percolation on the dependence graph. This controls all three tests, even with arbitrary sites discarded. The noise flags need not be available. The endpoints admit exact bulk marginals across a zero-width cut.

Finite dependence means product marginals on any two separated sets before readout. It is stronger than correlation decay. The proof does not give a wall for arbitrary paths satisfying only the stated tests.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
