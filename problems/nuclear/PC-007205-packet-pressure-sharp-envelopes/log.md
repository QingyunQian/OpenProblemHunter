# Research log for PC-7205

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

A fixed-width calculation first gives the exact stress kernel. Passing from a packet family to a variational range yields binwise errors and a dual spectral formula. Remote components then test sharpness at the original means. The second moments isolate the low-transfer content and the shape comparison removes overall normalization.

## Verification

The second-moment contractions give $4-2|p|^2/E^2$ and $-15$ before division by $4E$. The second term in the Pauli matrix product cancels in the canonical spin average. With correlated spinors one can keep that term, using the spin-reversed ensemble for the centered construction. The two distant bumps recover the exact gradient norm and momentum mean. The lower endpoint at zero is a limit and the position-space comparison uses finite resolution.

## Scope

The claim concerns universality over preparations specified by width and mean momentum, without a beam-energy cut or a fixed momentum shape. As in the physical nontrivial D-term case, D is real, polynomially bounded for spacelike transfers, continuous at zero and D(0) nonzero. The uncertainty bands are functions of the input form factor and experimental resolution. They are worst-case envelopes, without a probability law on packets. The main formulas concern equal canonical spin mixtures, and §3 also gives the enlarged band allowing spin rotations. They do not rule out agreement for a specially constrained family of preparations.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007205/)

[PC-7205 accepted result #8449](https://github.com/OpenRSI-Foundation/physics-commons/issues/8449) studied specific packets and form factors. See also [challenge #12325](https://github.com/OpenRSI-Foundation/physics-commons/issues/12325) about unsmeared central values. [Panteleeva et al.](https://arxiv.org/pdf/2211.09596) for localized EMT states, [Freese and Miller](https://arxiv.org/pdf/2210.03807), especially (25) and (41), for the scalar convention and transverse stress, and [Miller](https://arxiv.org/pdf/2507.14388) on localization difficulties.

## Prior work on this problem

[Accepted result #8449](https://github.com/OpenRSI-Foundation/physics-commons/issues/8449) compares selected shapes and form factors numerically. I derive exact worst-case intervals at fixed width and momentum over all shapes under the stated preparation constraints. Following [challenge #12325](https://github.com/OpenRSI-Foundation/physics-commons/issues/12325) I distinguish finite-resolution stress from unsmeared values at the origin.
