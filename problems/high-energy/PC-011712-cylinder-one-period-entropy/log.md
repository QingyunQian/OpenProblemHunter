# Research log for PC-11712

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Starting with the known image metric, the one-period transfer was distinguished from a static thermal density matrix. Both the operator identity and a noncommuting example were checked before extracting the universal curvature term from planar modular response.

## Verification

The two radial null coordinates cover precisely the diamond. The two-level transfer has unit determinant and half-trace cosh(λa) cosh(λb). The fourth angular moment contributes 1/64 and the Hessian contributes 1/2. Direct expansion of the AdS area gives the same log term after the stress-tensor normalization. This does not determine the finite entropy.

## Scope

The comparison bounds do not determine the finite extensive part of the entropy or prove general-dimensional equality with the area. The nonlocal shape kernel fixes a universal logarithm using locality of the regulator-independent logarithmic term. Power divergences depend on regulator matching.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011712/)

- [PC-011712 in the official repository](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/585.json).
- [Casini, Huerta and Myers](https://arxiv.org/abs/1102.0440), [geometry of the cylinder map, Sec. 6.3](https://arxiv.org/abs/1407.8171).
- [Faulkner, Leigh and Parrikar, Eq. (6)](https://arxiv.org/pdf/1511.05179), [Lewkowycz and Parrikar on shape variations](https://arxiv.org/abs/1802.10103).

## Prior work on this problem

The deformed-hyperboloid map appears in arXiv:1407.8171 and the planar modular susceptibility is Eq. (6) of arXiv:1511.05179. The logarithmic coefficient itself is known. I combine these ingredients with a one-period thermal comparison, a noncommuting countercheck, and a replica-free UV matching calculation. No earlier solution was found for this issue ID.
