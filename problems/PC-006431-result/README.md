# PC-6431 · Domain monotonicity forces zero mass and vanishing interior capacity for every strictly sub-Euclidean round datum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Domain monotonicity of Bartnik mass with the exterior no-horizon condition](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6431)

**Partial result**. A reduction for the exact no-surrounding-horizon infimum. Both comparison domains can be smooth concentric balls in a single spherically symmetric metric. The individual infima still range over unrestricted admissible exteriors.

For each round datum of radius $`r`$ and $`H=2a/r`$ with $`0<a<1`$, monotonicity would force mass zero. Moreover every minimizing sequence would make the capacity of a fixed interior subball in the standard filled extension tend to zero, with an explicit mass-capacity inequality. A positive capacity floor for even one datum would disprove monotonicity.

A minimum over only round exteriors gives a strict reversal. The capacity floor for unrestricted exteriors is not proved, so this does not yet give an unrestricted counterexample.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
