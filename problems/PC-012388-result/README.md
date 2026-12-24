# PC-12388 · Continuum many parity-even duals on a connected hypergraph and a second net on every open path

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Generic spectral uniqueness of local observable nets for finite lattice Hamiltonians](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12388)

**Full solution**. The requested open-set counterexample alternative for fermionic nets. I give a fixed connected bounded-range hypergraph for every sufficiently large size with continuum many inequivalent presentations for generic input, already within the same net type.

The generic number here is constant and infinite, so a zero-dual inference fails. Separately, for ordinary nearest-neighbor paths there is a tensor-product rival for every parity-even presentation if other admissible types are allowed.

The continuum example allows hyperedges as in the question. It does not assert infinite within-type multiplicity for a uniform nearest-neighbor path or address all gauge nets. Full Fock space including both parities is essential.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
