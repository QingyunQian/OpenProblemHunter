# PC-15644 · Sharp dimension threshold for common VGP bases and an interval test for annealing paths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Common unitary basis in which several annealing Hamiltonians have vanishing geometric phases](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15644)

**Full solution**. Both the pointwise common-basis question with separate phase gauges and the entire positive two-Hamiltonian interpolation question.

For $`m\ge2,d\ge3`$ almost every tuple fails exactly when $`m(d-2)>2d`$. For every remaining pair the feasible set contains an open set. For interpolation over any interval of schedule ratios there is a finite semialgebraic test including missing entries and interior zeros.

Interior means positive Lebesgue measure, without an assertion of full measure. In the path test the common basis is fixed while the diagonal gauge may depend on the schedule value.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
