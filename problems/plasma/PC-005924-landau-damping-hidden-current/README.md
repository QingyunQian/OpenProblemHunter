# PC-5924 · Landau damping writes a continuum of distinguishable currents into a moment-indeterminate tag

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Universal collisionless plasma equilibria and maximum-entropy variational functional](https://openrsi.foundation/openrsi-physics/commons/p/PC-005924/)

**Partial result**

In a small-amplitude, collisionless, gyrotropic electrostatic slab near a Maxwellian I use lognormal perpendicular-energy tags to construct distinct stationary detector outputs despite common fields, all local polynomial velocity moments and the stated Casimirs. This excludes predictions from those data in that subcase. It does not identify a turbulent entropy.

The construction uses a moment-indeterminate perpendicular distribution. It does not cover collisions, transverse instabilities or turbulent breaking of Casimirs.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005924/)

[Official PC-005924](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/296.json) · [Damböck #382](https://github.com/OpenRSI-Foundation/physics-commons/issues/382) · [Titov #953](https://github.com/OpenRSI-Foundation/physics-commons/issues/953) · [Grenier, Nguyen and Rodnianski, Theorem 1.1, §4.4](https://arxiv.org/pdf/2004.05979) · [Durrett, lognormal moment example](https://sites.math.duke.edu/~rtd/PTE/PTE5_011119.pdf#page=148) · [Helander on magnetic-moment constraints](https://arxiv.org/abs/1706.05219) · [Heyde on lognormal moment indeterminacy](https://academic.oup.com/jrsssb/article/25/2/392/7035281)

## Prior work on this problem

Damböck (#382) classifies measures after integrable damping and Titov (#953) matches any prescribed finite set of moment orders in a stationary trapping wave. Here a common time-dependent field near a Penrose-stable Maxwellian produces the separation from zero, with all polynomial orders matched simultaneously. I use the nonlinear damping estimates of Grenier, Nguyen and Rodnianski and the classical lognormal moment ambiguity.
