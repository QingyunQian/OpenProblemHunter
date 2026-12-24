# PC-3660 · A three-mode tiger qubit violates the constellation exponent for a single number operator

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Dephasing exponent for infinite-support tiger codes with H1 ≠ 0](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3660)

**Negative result**. Disprove the proposed squared-matrix-element decay for unbalanced constraints, with an exact exponential rate.

For $`H=(4,4,-1)`$ at zero syndrome I obtain $`d_Z=4`$ but the squared transition for $`a_1^\dagger a_1`$ has rate $`10/128^{1/5}<4`$ in $`\alpha^2`$. The numerator collapses to one Fock shell.

The rate uses common incident coherent amplitude, as specified. The projected mean occupation is different. This counterexample leaves the balanced case untouched.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
