# PC-3276 · A full-space Dirac wall fixes the Clifford sign at every positive localizer scale

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Intrinsic sign convention for even-dimensional spectral localizers](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3276)

**Full solution**. Internal choice of representation for oriented boundary flow in even dimension, with the necessary reference-side convention.

With normal first, positive crossing into the sample, and tangential chirality defined in the proof, choose $`\Gamma_1\cdots\Gamma_d\Gamma_0=(-1)^m i^m`$. The half-signature jump is then the physical chirality. An absolute sign needs a zero reference.

This fixes a convention by an intrinsic generator calculation. It does not assert a bulk-boundary theorem for arbitrary gapless Hamiltonians or unconstrained choices of probe scale.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
