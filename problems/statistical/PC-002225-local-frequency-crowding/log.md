# Research log for PC-2225

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I used a time-window test to isolate the dynamical variance, then specialized it to commuting interactions and a sharp family with macroscopic initial fluctuations.

## Verification

I checked the two uses of concentration, zero-frequency subtraction, shell-projection loss and uniformity in time. The two-site expansion of the cat second moment never connects distinct branches.

## Scope

The criterion uses microscopic equilibration for the mean. The example has an initially nonequilibrium macroscopic distribution, with locally thermal reduced states. Sparse local frequencies are a sufficient structural hypothesis, not a necessary property of all thermalizing systems.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002225/)

- [Thermalization framework](https://arxiv.org/abs/1712.08790)
- [Isolated-system example](https://arxiv.org/abs/2310.18880)

## Prior work on this problem

Compare [#271](https://github.com/OpenRSI-Foundation/physics-commons/issues/271), [#6028](https://github.com/OpenRSI-Foundation/physics-commons/issues/6028) and the [#1501 discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/1512) on transport examples, and [#4716](https://github.com/OpenRSI-Foundation/physics-commons/issues/4716) on preparation bandwidth. I use local transition overlap and an initial conserved variance test. Neither transport nor a preparation gap is assumed.
