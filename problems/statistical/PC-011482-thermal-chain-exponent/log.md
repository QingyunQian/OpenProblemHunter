# Research log for PC-11482

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The construction keeps the finite-volume selection rule unchanged across temperatures. Its first part transfers a uniform estimate on an arbitrary admissible base to the decorated model. The final part supplies a stationary frozen example and checks which disorder survives gauging. The conclusion distinguishes the continuous exponent in this construction from the unresolved independent-coupling case.

## Verification

Free boundary marginalization of an attached tree contributes the same factor for either root sign. For distinct long paths a uniform anchor gives a decay bound even conditional on the geometry. For one path the number of possible origins supplies the factor m canceled by the angular intensity. Integrating over orientations gives an integrable bound at both ends exactly because 0<a<q. The boundary proof separates short open strings from the low-activity interior gas and the power law is stated after disorder averaging.

## Scope

The stationary ergodic sample retains gauge-invariant random frustration and continuous bond magnitudes. The explicit base has special planar order, and rare finite attachments dominate the exponent. The transfer result for other frozen bases is conditional. Temperature variation in the independent Edwards–Anderson model remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011482/)

[PC-11482 and its review findings](https://openrsi.foundation/openrsi-physics/commons/p/PC-011482/) · [Newman, Read and Stein, Eqs. 15–16](https://arxiv.org/pdf/2204.10345) · [Kuang, #9052 and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9052) · [Kuang, #11714 and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11714)

## Prior work on this problem

The related constructions in [Kuang #9052](https://github.com/OpenRSI-Foundation/physics-commons/issues/9052) and [Kuang #11714](https://github.com/OpenRSI-Foundation/physics-commons/issues/11714) were challenged on selection and disorder grounds. See also [#13996](https://github.com/OpenRSI-Foundation/physics-commons/issues/13996) for a layered comparison on a different question. Here the temperatures share a free-volume rule and a single disorder law. Thermal transmission on attached paths produces the varying exponent.
