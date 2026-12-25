# PC-3314 · An exact molecular point-to-set length hidden by a fixed-count positional overlap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Orientation-resolved point-to-set detection of local motifs in a molecular glass former](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3314)

**Full solution**. Solvable supercooled branch of a single-file lattice gas of polar dumbbells. Both molecular positions and orientations equilibrate in each fixed-count cavity.

The growth is visible only in the polar motif after the trivial number constraint is removed. An exact annealed cavity exponent differs from twice the bulk exponent because both replicas share the particle count. I give finite-radius overlap moments as well as both asymptotic lengths.

This is a deliberately solvable confined lattice model with an explicit competing crystal branch. It is an existence example for conventional orientational order in a supercooled branch. It does not establish that this length controls structural slowing in a bulk glass.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
