# PC-14689 · Charge-blindness and a number-sensitive flash instrument on prescribed timelike tracks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A Lorentz-covariant GRW flash law with changing particle number](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14689)

**Partial result**. The construction is conditional on prescribed timelike modes and encounter events. This extra geometry fixes the possible flash locations. The law has covariant transformation properties for the state and geometry together. It does not supply a state-only solution of condition (b).

The original charge instrument is blind to particle conversion. Replacing the jump by $`\sqrt{\lambda N}`$ makes conversion observable. Starting from a heavy particle the no-flash probability differs from the zero-conversion law at order $`-\lambda\epsilon^2 t^3/3`$. On the prescribed geometry the modified instrument has normalized probabilities, bounded energy drift, vacuum stability and a localization scale between $`1/(\lambda w)`$ and $`2/(\lambda w)`$ for charge $`w`$.

The original charge law and the modified number law have different decay and energy properties. Both require the prescribed network. A general relativistic flash theory determined by an initial matter state alone is outside this result.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
