# PC-90695 · Exponential decay at every positive temperature for H at least 12, with a sharp worst-field threshold

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Bragg glass or not: does the three-dimensional random-field XY model have a phase with power-law order?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90695)

**Partial result**. The strong-field region of SRO for the full thermal and disorder average. The proof includes the endpoint at each finite inverse temperature, and a high-temperature strip at every field.

In chord distance the conditional kernel contracts with coefficient strictly below $`1/|W|`$ at every nonzero local field. This gives SRO for $`H\ge12`$ at every finite positive inverse temperature and for $`\beta<\sqrt2/6`$ at every field. At $`H>12`$ the bound is uniform down to zero temperature. The number 12 is sharp for temperature-uniform mixing for arbitrary deterministic directions.

The sharpness example is a deterministic alternating field. It does not imply a random-field transition at 12. Neither global alternative has been proved here.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
