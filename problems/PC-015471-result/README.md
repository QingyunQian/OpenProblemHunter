# PC-15471 · Exact sampling below a sharp gate-local identifiability threshold for concordant circuits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Classical sampling cost of concordant circuits as a function of basis ambiguity](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15471)

**Partial result**. A polynomial bit-cost sampler when fewer than $`D/d`$ input labels on each gate are nonsingletons, and a growing-support lower bound in the matrix-entry model. Here $`D=d^k`$ for that gate.

The sufficient promise includes $`A<D/d`$ and does not require finding the degenerate sectors. A support-count test recovers the local axes, then threshold matching recovers an exact admissible permutation. The threshold is sharp for inferring axes from the gate and input axes alone when $`D/d`$ is even. Even at $`A=0`$, unrestricted matrix-entry access for growing support has an exponential worst case in $`k`$.

This does not classify all bounded-support promises, notably the two-qubit one-pair threshold, or prove hardness for gates supplied by succinct circuits. The negative statement concerns individual matrix-entry queries only.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
