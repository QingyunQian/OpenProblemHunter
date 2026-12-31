# PC-91140 · Sharp joint error allocation on expanding ice-flow backgrounds and improved unrestricted bounds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[How accurately must flow direction be measured to resolve ice thickness near zero basal slip?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091140/)

**Partial result**

I give joint direction and elevation tests for every limiting thickness peak. For an interval of nonconstant sinusoidal limiting slopes the tests are necessary and sufficient after optimization over all peak positions and microstructures. Finite network flows construct asymptotically optimal pairs. This improves the unrestricted lower bound of #12548 at every positive tolerance ratio, and improves its unrestricted upper bound on an open interval about the crossover of the two powers.

This is partial progress. The unrestricted liminf and limsup are enclosed more tightly but their equality is unresolved. The matching criterion concerns sequences whose common limiting slope is prescribed, without a prescribed convergence rate.

## Reproduction

The [proof](submission/solution.md) includes the sharp scalar inequalities and the construction. Run python3 verify.py in submission/ with the standard library for independent exact cut versus flow comparisons, profile integrations and elementary bound checks.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091140/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10093)

[Zhang and Cui, §§5–8](https://github.com/DelicateNorman/ice-direction/blob/cdfad75f31c0d0484c7a2b1f292e633287f03ea2/proof.md) derive the scaling and flux-coordinate estimates. [Ma, #12548](https://github.com/yuema137/physics-commons-tasks/blob/709be14fa02d7692847d8c4527727fed7d806523/results/pc-091140-slip-contrast/proof.txt) gives the thin-layer reduction, separate primitive bounds and triangular-wave construction used here. [McGeorge et al.](https://arxiv.org/abs/2108.00854) provide the physical inversion context.
