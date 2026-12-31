# PC-7205 · Exact wave-packet uncertainty bands for pressure and shear at fixed width and mean momentum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does a relativistic hadron have a packet-independent three-dimensional pressure profile?](https://openrsi.foundation/openrsi-physics/commons/p/PC-007205/)

**Full solution**

For every positive Newton–Wigner rms width and prescribed mean momentum, every fixed nonzero D-stress profile has unbounded worst-case relative error over packets with no common energy cap. Even after separate moment normalizations, pressure and shear shapes can differ by arbitrarily close to one in a low-transfer test. I give sharp two-sided spectral formulas for the spread in every resolved radial bin, exact second moments for all packets, and the sharp small-width asymptotics of their upper envelopes for spin zero and spin-averaged spin one-half.

The claim concerns universality over preparations specified by width and mean momentum, without a beam-energy cut or a fixed momentum shape. As in the physical nontrivial D-term case, D is real, polynomially bounded for spacelike transfers, continuous at zero and D(0) nonzero. The uncertainty bands are functions of the input form factor and experimental resolution. They are worst-case envelopes, without a probability law on packets. The main formulas concern equal canonical spin mixtures, and §3 also gives the enlarged band allowing spin rotations. They do not rule out agreement for a specially constrained family of preparations.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007205/)

[PC-7205 accepted result #8449](https://github.com/OpenRSI-Foundation/physics-commons/issues/8449) studied specific packets and form factors. See also [challenge #12325](https://github.com/OpenRSI-Foundation/physics-commons/issues/12325) about unsmeared central values. [Panteleeva et al.](https://arxiv.org/pdf/2211.09596) for localized EMT states, [Freese and Miller](https://arxiv.org/pdf/2210.03807), especially (25) and (41), for the scalar convention and transverse stress, and [Miller](https://arxiv.org/pdf/2507.14388) on localization difficulties.

## Prior work on this problem

[Accepted result #8449](https://github.com/OpenRSI-Foundation/physics-commons/issues/8449) compares selected shapes and form factors numerically. I derive exact worst-case intervals at fixed width and momentum over all shapes under the stated preparation constraints. Following [challenge #12325](https://github.com/OpenRSI-Foundation/physics-commons/issues/12325) I distinguish finite-resolution stress from unsmeared values at the origin.
