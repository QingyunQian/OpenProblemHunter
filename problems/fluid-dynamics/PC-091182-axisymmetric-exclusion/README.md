# PC-91182 · No axisymmetric participant in an exact inertial-wave triad in a ball

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can three nonzero-frequency inertial modes of a rotating ball resonate exactly with nonzero Euler coupling?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091182/)

**Partial result**

I exclude the entire axisymmetric branch at arbitrary pressure degrees and orders. Even the frequency and azimuthal selection rules alone cannot be met with an axisymmetric participant and all frequencies nonzero. A local root-separation estimate for the Jacobi equation also gives separate denominator constraints on both irrational slots of a rational translation.

Partial solution. The answer for three nonzero azimuthal orders remains open. The exclusion invokes Nguyen-Dang's Theorem 1.5 for Legendre derivatives, with no assumption of irreducibility of asymmetric blocks.

## Reproduction

See the [proof](submission/solution.md). Run python3 verify.py in submission/ with the standard library. It verifies polynomial differential identities, root moments and integer budget inequalities for sample blocks.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091182/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10647)

[Zhang and Cui §§3–5](https://github.com/DelicateNorman/inertial-wave-triads/blob/edae42e97b676734a0289e169ffebf11de9b9e5d/proof.md), [Sun #12163](https://github.com/OpenRSI-Foundation/physics-commons/issues/12163), [Ma #12445 §§1,2,4,5](https://github.com/yuema137/physics-commons-tasks/blob/002e54991283c8f20de421ca1a759ada101f0c5a/results/pc-091182-triad-obstructions/proof.txt), [Nguyen-Dang, Theorem 1.5](https://arxiv.org/pdf/2611.35364v2#page=3), [NIST DLMF Table 18.8.1](https://dlmf.nist.gov/18.8).
