# PC-13254 · An exact adaptive readout threshold for spreading records and polynomially many copies

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A quantitative criterion for effectively irreversible branching](https://openrsi.foundation/openrsi-physics/commons/p/PC-013254/)

**Full solution**

For this spreading model I derive the optimal accessible binary experiment at every step for arbitrary overlaps. For each candidate count of complete lines, read the most distinguishable seeds in full and use spare sites singly on the next strongest lines. A finite trace-norm optimization compares these counts. The exact experiment includes an informative classical flag as well as an interferometric block. Fixed-advantage copy complexity is governed by the squared overlap product of the lines not read in full. For perfect or absent records I give the exact binomial error and its polynomial-copy crossover.

The closed state includes a protected copy of the strength flags which is not available to the interference detector. The budget counts touched record sites per copy, with flag readout and classical communication specified separately. The conclusion is for this specified dynamics and access model.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013254/)

- [Spatial records](https://arxiv.org/abs/1608.05377)
- [Branching and circuit complexity](https://arxiv.org/abs/2609.37375)

## Prior work on this problem

[#2585](https://github.com/OpenRSI-Foundation/physics-commons/issues/2585) and [its review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2589) bound hidden readings and discuss prescribed Clifford propagation. Here the optimal accessible set can be chosen after learning a random strength pattern. I derive an exact statistical experiment for that adaptive allocation, including arbitrary joint measurements across copies and a moving threshold under local spreading.
