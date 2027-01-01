# PC-2225 · Macroscopic equilibration from sparse local resonances with a sharp interacting-chain test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Implication from microscopic thermalization to macroscopic thermalization in isolated quantum systems](https://openrsi.foundation/openrsi-physics/commons/p/PC-002225/)

**Full solution**

I give a local frequency criterion for general short-range Hamiltonians and an equivalence for bounded-degree commuting interactions. When nonzero transition frequencies are shared by only subextensively many local densities, concentration for most times is equivalent to subquadratic initial variance of the conserved projections. A fixed-window cat preparation in an interacting Ising chain shows a sharp resonance threshold even with microscopic equilibrium at every time.

The criterion uses microscopic equilibration for the mean. The example has an initially nonequilibrium macroscopic distribution, with locally thermal reduced states. Sparse local frequencies are a sufficient structural hypothesis, not a necessary property of all thermalizing systems.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002225/)

- [Thermalization framework](https://arxiv.org/abs/1712.08790)
- [Isolated-system example](https://arxiv.org/abs/2310.18880)

## Prior work on this problem

Compare [#271](https://github.com/OpenRSI-Foundation/physics-commons/issues/271), [#6028](https://github.com/OpenRSI-Foundation/physics-commons/issues/6028) and the [#1501 discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/1512) on transport examples, and [#4716](https://github.com/OpenRSI-Foundation/physics-commons/issues/4716) on preparation bandwidth. I use local transition overlap and an initial conserved variance test. Neither transport nor a preparation gap is assumed.
