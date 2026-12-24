# PC-15824 · A ray-and-data certificate for exact process fidelity, including singular channels

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Which pure-state fidelity data determine the process fidelity uniquely?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15824)

**Partial result**. A general facial-reduction and linear-span decision procedure for exact survival constraints (including fixed averages, arbitrary nonzero errors, and boundary data, with no full-rank channel assumption). On boundary data it requires nested semidefinite feasibility solves and does not give an explicit closed-form ray-and-data criterion, which remains open.

The procedure uses at most $`d^2-1`$ strict support reductions (standard spectrahedron facial reduction) from linear combinations of the probes and marginal constraints, followed by a linear span identity returning the fidelity if unique. Away from the boundary (full support) the criterion reduces explicitly to a signed projective two-design in the span of the measured combinations.

This exact spectrahedron decision procedure requires nested semidefinite feasibility solves on boundary data, rather than an explicit ray-and-data formula. Near-singular noisy data require a separate conditioning analysis.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
