# PC-10283 · A zero-cost bisection of good quantum Tanner codes, and a sufficient condition for expansion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Uniform intrinsic syndrome cost across balanced cuts of quantum Tanner codes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10283)

**Full solution**. Does the construction in Chu's Theorem 6.1 force a linear intrinsic cost at every fixed balance?

No. For admissible fixed degree and component codes the square qubits admit an exact bisection with $`\chi=0`$ at every length. Conversely, coordinate indecomposability of both components suffices for linear cost at every fixed balance in the expanding double-cover construction.

This is an existence counterexample to the universal guarantee. The components are selected once before the block length grows. The positive statement has an additional hypothesis.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
