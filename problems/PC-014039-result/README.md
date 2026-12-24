# PC-14039 · Opposite extensive branch gaps for the same smooth field packets under two mesh refinements

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Continuum limit of the Taylor-McCulloch branchiness C_I - C_D for lattice-regulated quantum fields](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14039)

**Full solution**. Regulator dependence alternative for the unweighted one- and two-qubit rule with arbitrary pairs. The states are fixed one-particle packets of a free number-conserving field. No reference-vacuum complexity is used.

Two quasi-uniform meshes with the same number of qubits give opposite signs of order inverse mesh width for the same branch pair. Even the good-decomposition verdict can therefore depend on the regulator. No state-independent increasing affine calibration produces a common separating verdict on the tested pairs.

This refutes universal regulator independence of the bare rule. It does not preclude a preferred uniform discretization, geometry-dependent costs, or a continuum definition on a restricted regulator class.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
