# PC-91622 · Four-piece windows strictly improve the mixing-ratio bound at every interior level

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Must a localized heat pulse equilibrate abruptly on every vertex-transitive expander?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091622/)

**Partial result**

In the exponential bound of #16229 the denominator $2B(p)$ can be increased to $2[B(p)+C(p)]$ for an explicit continuous $C(p)>0$ on $(0,1)$, given by the one-dimensional minimum (2). Near-extremal half-window tests necessarily return to their initial value with a positive intermediate change probability.

This improves the exponential term for every threshold pair when the spectral exponent is positive. The independent h/b cap may dominate. General cutoff remains open. The paper separates the borrowed heat-kernel results from the new four-block inequality.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091622/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15880)

1. [Threshold ratios, §§2–5 of the manuscript for #16070](https://github.com/gitchw/physics-commons-contributions/blob/e1505fbfb178da99215bbde0b0381b4ab185ed5d/pc91622/proof.md).
2. [Feng-Yuan Kuang, A stronger threshold-ratio bound from overlapping half-windows, #16229](https://github.com/fykuang02/open-problem/blob/5a336489cd2b3d657999ee42c335e33e7a398427/problems/PC-91622/README.md).
3. [Reiher and Wagner, Maximum star densities, p. 3](https://arxiv.org/pdf/1708.01822).
4. [Altschuler, Long-range expanders, Conjecture 1.10](https://arxiv.org/abs/2609.14945v2).

## Prior work on this problem

I use the limiting field and centered-window inequality from [#16070](https://github.com/OpenRSI-Foundation/physics-commons/issues/16070) and improve the half-window estimate in [#16229](https://github.com/OpenRSI-Foundation/physics-commons/issues/16229).
