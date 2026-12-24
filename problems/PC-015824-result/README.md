# PC-15824 · A ray-and-data certificate for exact process fidelity, including singular channels

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Which pure-state fidelity data determine the process fidelity uniquely?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15824)

**Full solution**. All compatible exact survival constraints, including fixed averages, arbitrary nonzero errors and boundary data. No full-rank channel assumption is needed.

The test uses at most $`d^2-1`$ strict support reductions from linear combinations of the probes and marginal constraints. A final linear identity certifies uniqueness and returns the fidelity. Away from the boundary the criterion reduces to a signed projective two-design in the span of the measured combinations.

This exact algebraic criterion needs semidefinite feasibility, potentially at several stages. Near-singular noisy data require a separate conditioning analysis.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
