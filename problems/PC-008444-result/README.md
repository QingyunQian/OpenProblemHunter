# PC-8444 · A nonperturbative subgap vortex spectrum with a zero-mode deletion test and a trivial mimic

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Subgap harmonic emission from a vortex-bound Fu–Kane Majorana mode](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8444)

**Full solution**. Conditional spectrum for a specified circular Fu–Kane core projection, a flat-top pulse and a surrounding off-resonant pair channel. A model-independent uniqueness claim from a harmonic list is impossible.

For gap $`6.25\hbar\omega`$, level spacing $`1.3\hbar\omega`$, drive $`0.9\hbar\omega`$ and damping $`0.12\omega`$, the core radiates odd harmonics 1, 3 and 5 in gap. The third and fifth dipole radiation powers relative to the first are 0.01775 and 0.00000603. Cutting only the zero-mode vertices removes the cold core signal in this model. A trivial pair transition can mimic it exactly.

A projected electric dipole model with specified parameters. They are not inferred from any sample. The conclusions do not require every vortex to have these matrix elements. No assertion of a universal power, topology witness or experimental detection. The field is the screened local field.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
