# PC-5662 · Identical norm quantiles for elastic phase scattering and two-copy chaotic circuits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Concentration of operator Schmidt component norms in integrable and chaotic spin chains](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5662)

**Full solution**. Counterexample branch for local circuits with a common probe, time per site and Schmidt convention. Here chaos is measured dynamically by Haar two-copy scrambling in a random circuit.

At each size the median is one and every fixed interquantile width vanishes on both sides, even though the probe spreads ballistically. The two-copy dynamics of one ensemble agree exactly with Haar brickwork. The other circuit has an extensive commuting hierarchy and entangling collisions.

This rules out a general separator for the stated circuit class. It leaves open more restrictive tests imposing growing operator Schmidt rank, non-Clifford chaos in higher moments, spectral chaos of a fixed Floquet operator, or the particular XXZ comparison.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
