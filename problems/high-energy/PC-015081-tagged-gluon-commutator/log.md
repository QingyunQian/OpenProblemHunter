# Research log for PC-15081

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the explicit logarithm in the source with the single-tag ordered expansion, tested the resulting commutator on two distinct annuli, and isolated the assumptions still needed for a full dense-target calculation.

## Verification

I checked the two rapidity-triangle weights, the conversion from the amputated kernel, the sign of the virtual difference and the shift from p to q. The angular logarithm vanishes above the measured radius and has a fixed negative sign below it. The leading-power projection is applied after subtraction on compact target support.

## Scope

A negative test of a literal target-only replacement at the gluon LL level. It uses dilute high-energy factorization and a single-inclusive jet count. I do not claim the full dense CGC two-loop matching, the complete quark-channel coefficient, or a new universal kernel for other jet definitions.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015081/)

- [Official problem PC-015081](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/754.json).
- [Small-x factorisation in the target fragmentation region, Eqs. (10)–(13)](https://arxiv.org/pdf/2502.02634).
- [Resolved and unresolved BFKL operators, Sec. 2](https://arxiv.org/pdf/hep-ph/0111286).
- [Earlier inclusive BFKL jet construction](https://arxiv.org/abs/hep-ph/9606375) and [related quark fracture functions](https://arxiv.org/abs/2609.16953).

## Prior work on this problem

The original paper gives the explicit gluon rapidity logarithm in Eq. (12). Splitting the forward BFKL kernel into measured and unmeasured emission is standard. Here I evaluate the discrepancy of that measured-rung evolution from evolving just the dipole in the integrated target-jet expression, including virtual trajectories and projection onto the longitudinal hard factor. I found no prior solution for this ID.
