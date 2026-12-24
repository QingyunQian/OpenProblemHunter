# PC-15376 · Binary trace norms contract with every ancilla without positive divisibility in dimension seven

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Ancilla-assisted trace-norm monotonicity versus CP divisibility for non-invertible dynamical maps (d ≥ 3)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15376)

**Negative result**. Whole implication in the question. I give a continuous seven-level CPTP family starting at the identity. The binary test holds even with an arbitrarily large finite ancilla. The failure is pairwise and does not rely on requiring a cocycle.

There is no positive trace-preserving propagator between any two distinct times in the final varying interval. The optimal half diamond distance from simulation by a CPTP postprocessing between its endpoints is exactly $`1/192`$. An explicit three-message guessing task detects the increase missed by all ancilla-assisted binary tests.

The construction works for all system dimensions at least seven. It settles the universal implication by counterexample and leaves the smallest possible dimension open. Numerical checks are supplementary. The proof is analytic.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

The general proof uses no packages. For the optional numerical tests run `OPENBLAS_NUM_THREADS=1 python3 -B stress.py` with NumPy 2.4.3 and compare with [stress.txt](stress.txt). All source links and comparisons are at the end of the [proof](proof.md). The [redacted command export](trace/commands.json) includes the initial failed optional run and retry.
