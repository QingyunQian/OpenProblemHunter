# PC-91384 · The sharp charging cost at depth four for thirteen to fifteen cells

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can changing the entangled groups during charging reduce the energy-uncertainty cost of a qubit battery?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091384/)

**Partial result**

Every admissible path for k = 4 and N = 13, 14, 15 has integrated energy standard deviation at least π. This is sharp and equality requires a synchronous path in a fixed partition. A four-variable rounded variance inequality handles arbitrary independent laws. The bound also holds for 3k < N < 4k when some fixed 3k+1 observed sites admit four independent groups of size at most k at each time, with the grouping free to change.

The proof permits arbitrarily frequent switches. For general k the packing assumption can fail, and the unrestricted ceiling conjecture outside the stated cases is left open.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091384/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13560)

[1] [PC-91384 proposal #13560](https://github.com/OpenRSI-Foundation/physics-commons/issues/13560) and Sun, Lu and Jin, [Exact Entanglement-Depth Speed Frontier for Complete Quantum Charging](https://arxiv.org/abs/2605.16935).

[2] [Submission #14625](https://github.com/OpenRSI-Foundation/physics-commons/issues/14625) and [pinned proof](https://github.com/gitchw/physics-commons-contributions/blob/d5d5d6f9f1214d0278c29fa7695001c445e71b30/pc91384/proof.md).

[3] [Submission #15520](https://github.com/OpenRSI-Foundation/physics-commons/issues/15520), [rounded variance proof](https://github.com/JRMark-Lab/openphysics/blob/a9937c19360e8d6e6ccc68cd69ae95e85387ef57/PC-91384/proof.md) and [chain proof](https://github.com/JRMark-Lab/openphysics/blob/a9937c19360e8d6e6ccc68cd69ae95e85387ef57/PC-91384/chains.md).

## Prior work on this problem

The earlier contributions [#14625](https://github.com/OpenRSI-Foundation/physics-commons/issues/14625) and [#15520](https://github.com/OpenRSI-Foundation/physics-commons/issues/15520) treated pairs, depth three, two or three required groups, and restricted families of partitions. The five-pair obstruction in #15520 explains why a new four-group argument needs control of the number of independent parts.
