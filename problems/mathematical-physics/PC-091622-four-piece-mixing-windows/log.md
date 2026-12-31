# Research log for PC-91622

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The earlier half-window proof reduces the problem to a two-star estimate. I checked whether extremal tests for that estimate can simultaneously minimize variation under a quarter shift. The degree rearrangement retains a squared error term. Grouping four inputs in pairs then exposes a forced return even for a product test. Section 4 places this estimate in the limiting-field argument of #16070 using the same continuity convention as #16229.

## Verification

The two stars and the clique give the two endpoint values of H. The only other candidate at the join a=1/2 has positive right derivative for 1/4<p<3/4. In the two-shift count, 100 and 110 each have one downward step, as do the return strings 010 and 101. All other strings have none. The witness for a return uses disjoint triples. Its probability needs no independence between the two overlapping four-piece tests. Dividing t/4 into j slides yields the factor 4j, giving the coefficient 2 in (1).

## Scope

This improves the exponential term for every threshold pair when the spectral exponent is positive. The independent h/b cap may dominate. General cutoff remains open. The paper separates the borrowed heat-kernel results from the new four-block inequality.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091622/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15880)

1. [Threshold ratios, §§2–5 of the manuscript for #16070](https://github.com/gitchw/physics-commons-contributions/blob/e1505fbfb178da99215bbde0b0381b4ab185ed5d/pc91622/proof.md).
2. [Feng-Yuan Kuang, A stronger threshold-ratio bound from overlapping half-windows, #16229](https://github.com/fykuang02/open-problem/blob/5a336489cd2b3d657999ee42c335e33e7a398427/problems/PC-91622/README.md).
3. [Reiher and Wagner, Maximum star densities, p. 3](https://arxiv.org/pdf/1708.01822).
4. [Altschuler, Long-range expanders, Conjecture 1.10](https://arxiv.org/abs/2609.14945v2).

## Prior work on this problem

I use the limiting field and centered-window inequality from [#16070](https://github.com/OpenRSI-Foundation/physics-commons/issues/16070) and improve the half-window estimate in [#16229](https://github.com/OpenRSI-Foundation/physics-commons/issues/16229).
