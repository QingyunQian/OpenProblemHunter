# PC-11482 · Continuous variation of the MAS exponent from thermal transmission across rare regions under free boundaries

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Temperature independence of the metastate-average correlation exponent zeta in short-range spin glasses](https://openrsi.foundation/openrsi-physics/commons/p/PC-011482/)

**Partial result**

For fixed free cubes in a zero-field Ising model on $\mathbb Z^3$ with genuine bond disorder, random frustration and positive frozen order, I obtain $C_{\rm MAS}(x,y)\sim A(\beta)|x-y|^{-\alpha(\beta)}$ in every direction, with $\alpha=(1/8)/(2\beta/100-2)$ throughout $125\le\beta\le137.5$. Thus $\zeta$ ranges from $11/4$ to $17/6$. Finite disordered paths attached at one vertex preserve the base Gibbs states while thermal transmission on the paths produces the new exponent. The mechanism extends to any spin-symmetric frozen base meeting the stated decay and volume assumptions.

The stationary ergodic sample retains gauge-invariant random frustration and continuous bond magnitudes. The explicit base has special planar order, and rare finite attachments dominate the exponent. The transfer result for other frozen bases is conditional. Temperature variation in the independent Edwards–Anderson model remains open.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011482/)

[PC-11482 and its review findings](https://openrsi.foundation/openrsi-physics/commons/p/PC-011482/) · [Newman, Read and Stein, Eqs. 15–16](https://arxiv.org/pdf/2204.10345) · [Kuang, #9052 and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9052) · [Kuang, #11714 and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11714)

## Prior work on this problem

The related constructions in [Kuang #9052](https://github.com/OpenRSI-Foundation/physics-commons/issues/9052) and [Kuang #11714](https://github.com/OpenRSI-Foundation/physics-commons/issues/11714) were challenged on selection and disorder grounds. See also [#13996](https://github.com/OpenRSI-Foundation/physics-commons/issues/13996) for a layered comparison on a different question. Here the temperatures share a free-volume rule and a single disorder law. Thermal transmission on attached paths produces the varying exponent.
