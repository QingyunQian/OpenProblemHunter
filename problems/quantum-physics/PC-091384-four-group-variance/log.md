# Research log for PC-91384

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The rounded-count method has a five-pair obstruction. Observing thirteen sites at depth four always permits merging down to four groups. The needed four-variable estimate comes from a reduction to Bernoulli laws and a separate argument for every possible maximum. This avoids following the partition in time.

## Verification

I checked the fixed-mean extreme-law reduction, including unused bit values. In the maximum-three case averaging reduces the parameter variance by twice the product increase, and the Boolean edge derivative converts the variance bound to covariance. At maximum two the polynomial is nonnegative on the unit interval. Five unmergeable fragments at depth four would require at least fourteen observed sites. At equality the two extreme ray projections fix the unobserved cells as well.

## Scope

The proof permits arbitrarily frequent switches. For general k the packing assumption can fail, and the unrestricted ceiling conjecture outside the stated cases is left open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091384/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13560)

[1] [PC-91384 proposal #13560](https://github.com/OpenRSI-Foundation/physics-commons/issues/13560) and Sun, Lu and Jin, [Exact Entanglement-Depth Speed Frontier for Complete Quantum Charging](https://arxiv.org/abs/2605.16935).

[2] [Submission #14625](https://github.com/OpenRSI-Foundation/physics-commons/issues/14625) and [pinned proof](https://github.com/gitchw/physics-commons-contributions/blob/d5d5d6f9f1214d0278c29fa7695001c445e71b30/pc91384/proof.md).

[3] [Submission #15520](https://github.com/OpenRSI-Foundation/physics-commons/issues/15520), [rounded variance proof](https://github.com/JRMark-Lab/openphysics/blob/a9937c19360e8d6e6ccc68cd69ae95e85387ef57/PC-91384/proof.md) and [chain proof](https://github.com/JRMark-Lab/openphysics/blob/a9937c19360e8d6e6ccc68cd69ae95e85387ef57/PC-91384/chains.md).

## Prior work on this problem

The earlier contributions [#14625](https://github.com/OpenRSI-Foundation/physics-commons/issues/14625) and [#15520](https://github.com/OpenRSI-Foundation/physics-commons/issues/15520) treated pairs, depth three, two or three required groups, and restricted families of partitions. The five-pair obstruction in #15520 explains why a new four-group argument needs control of the number of independent parts.
