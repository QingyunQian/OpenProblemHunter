# PC-2261 · Both entropy orderings for specially prepared states on the same pair of exchange chains

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Late-time entanglement in matched local spin chains with commuting and noncommuting charges](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2261)

**Partial result**. An existence example for specially prepared states on a matched exchange pair. The theorem on bounded-range integrals is a limited diagnostic of nonintegrability. It does not imply chaotic dynamics or isolate the three charges.

For the specified partial-cell cut the singlet-minus-commuting mean entropy in nats is $`1-2\log 2`$ in one preparation. The reviewer's alternative choice of the cell vector $`b`$ gives $`2\log 2-1`$ at unchanged exchange, spectrum and cut. More strongly, on the *original fixed pair of Hamiltonians* a family of initial cell products gives $`w\log 2-(1-w)(2\log 2-1)`$ for $`0\le w<1`$, with exactly matched energy distributions between the two chains for each $`w`$. Both sector Haar predictions have the same extensive and constant terms. The Hamiltonians are related by a repeated one-cell unitary commuting with all cell swaps. Every one-cell operator commuting with $`h`$ gives a conserved sum, an algebra of dimension $`254^2+2=64518`$ including a noncommuting SU(2) set even in the commuting-charge chain. Neither sign can be assigned to the charge type.

This tests the stated freedom to choose initial states. It shows why nonintegrability plus energy concentration alone do not imply typicality. There are extra collective symmetries and an invariant permutation-symmetric subspace. I make no claim about a generic quench with only the three charges.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
