# Research log for PC-9805

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The argument replaces simple interpolation of an individual block by a sum over vorticity amplitudes. This gives a summable weighted flux estimate and permits a slowly increasing loss in the hypothesis. A periodic shear distinguishes the criterion from an L^{3/2} assumption.

## Verification

Radial integration by parts uses the signed disk integral before taking absolute values. The geometric summation of the high-amplitude contribution requires p>1. The multiplier contributes 2^{-j} and the cubed block weight converts to 2^{-2j}, exactly canceled by the envelope. The weight ratio bound allows the flux convolution. Divergence of the reciprocal weights yields one common subsequence in integrated total variation.

## Scope

The condition allows sign cancellation and logarithmic growth beyond the pointwise critical power. It imposes an extra hypothesis and does not exclude solutions with stronger circulation concentration. A stationary shear verifies that the condition applies to vorticities outside L^{3/2}.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009805/)

[PC-009805, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/490.json) · [Bruè, Colombo and Kumar](https://arxiv.org/abs/2408.07934) · [Huysmans](https://arxiv.org/abs/2612.05928) · [Cheskidov, Constantin, Friedlander and Shvydkoy](https://arxiv.org/abs/0704.0759)

## Prior work on this problem

Bruè, Colombo and Kumar construct nonconservative solutions at small p>1. Huysmans proves conservation at the spacetime 3/2 threshold. The dyadic flux method is classical. The additional estimate here uses amplitude splitting at a geometrically growing envelope and a divergent reciprocal weight, giving a signed-circulation test below that threshold. No matching issue was found.
