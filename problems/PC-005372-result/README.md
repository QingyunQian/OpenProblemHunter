# PC-5372 · The no-flash atom controls the physical state space of dynamical vacuum subtraction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physical state space of relativistic dynamical vacuum subtraction](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5372)

**Full solution**. Exact parametrization for any fixed well-defined ordinary joint unitary evolution with the one-shot qubit readouts of the question. Includes trace-one inputs without positivity or Hermiticity.

On the ordinary record algebra one can only transfer weight from the all-zero atom to the other records. For positive preparations the entire transfer budget is the ordinary vacuum probability of no flash ever. If the ordinary no-flash projection is zero, even signed normal inputs must be observationally vacuum. A field-block transform identifies the invisible directions.

The criterion is conditional on the specified dynamics. It does not assume a nonzero flash rate implies independent trials, or assume existence of a global infinite-volume propagator where none is defined. The explicit preparations can correlate field and incoming qubits.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
