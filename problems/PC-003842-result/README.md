# PC-3842 · Sharp stochastic comparison for a qubit and a strict current-bound gap for all nontrivial Dicke targets

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Validity of the conjectured Dicke-stochastic upper bound on feedback-stabilized Dicke state fidelity](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3842)

**Partial result**. The proposed stochastic bound is sharp for spin one half including arbitrary monitoring strength. In every finite spin a strict gap from the population-current relaxation follows without assuming stationary Markov feedback. Comparison to the tighter DS process for larger spins is unresolved.

The qubit benchmark dominates at every time in stochastic order. Its invariant probability is an explicit speed measure, with optimal infidelity asymptotic to $`3\gamma^2/(2u_{\max}^2)`$ at zero dephasing. In higher spin, simultaneous saturation of all mean-current bounds would force deterministic populations with strictly positive heterodyne quadratic variation. Compactness turns this into a uniform strict gap.

The all-spin obstruction does not order the two stochastic processes. The control here enters only the bounded drift, without innovations-proportional singular Hamiltonians. The two-level proof uses purity preserved by unit efficiency.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
