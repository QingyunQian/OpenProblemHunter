# PC-14165 · A polynomial sampler from connected log increments for nonunital noise in two dimensions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Polynomial-time classical sampling of two-dimensional circuits under strong nonunital noise](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14165)

**Full solution**. The entire strict reset regime in the problem, at any depth, with the usual polynomially computable local channel and gate descriptions.

A single output conditional can be evaluated to additive error $`u`$ in time polynomial in the circuit size and $`1/u`$. My sampler approximates log probability increments by enumerating connected sets of noise locations of size $`O(\log(n/\epsilon))`$. A subset inversion of univariate logarithms handles repeated vertices. The exponent does not grow with the depth or the area of a spatial sampling window.

Fixed geometry and fixed strict margin are essential to the stated polynomial bound. The result does not assert polynomial dependence on the inverse margin. The same algorithm works in other fixed dimensions with bounded gate size and degree.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
