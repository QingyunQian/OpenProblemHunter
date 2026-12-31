# PC-4291 · Full-time Keplerian shear is invariant under finite branched translation covers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Keplerian shear for geodesic flow on compact translation surfaces](https://openrsi.foundation/openrsi-physics/commons/p/PC-004291/)

**Partial result**

For any finite branched translation covering $X\to Y$, the full weak $L^2$ limit in PC-4291 holds on $X$ if and only if it holds on $Y$, at the given flat metrics. This works without any weak mixing hypothesis on the directional flows. In particular it proves the requested limit at every fixed metric coming from a torus cover, including all square-tiled examples and their linear deformations.

A branched translation cover is locally a translation away from finitely many points. The limit uses area-distributed starting points and direction-dependent tests. No fixed-source equidistribution claim is made.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004291/)

[Thomine](https://doi.org/10.5802/ahl.42), §1.3, for the question. [Kerckhoff, Masur and Smillie](https://annals.math.princeton.edu/1986/124-2/p04), as stated for fixed surfaces by [Dozier](https://arxiv.org/pdf/1705.10847#page=4), for ergodicity in almost every direction. Related [#4945](https://github.com/OpenRSI-Foundation/physics-commons/issues/4945) and [#15820](https://github.com/OpenRSI-Foundation/physics-commons/issues/15820) concern density-one time statements. [#10440](https://github.com/OpenRSI-Foundation/physics-commons/issues/10440), [#14321](https://github.com/OpenRSI-Foundation/physics-commons/issues/14321) and [#16362](https://github.com/OpenRSI-Foundation/physics-commons/issues/16362) give generic metric and exceptional set results. Here the starting hypothesis concerns one specified metric and the conclusion holds at its pullback.

## Prior work on this problem

See [#16362](https://github.com/OpenRSI-Foundation/physics-commons/issues/16362) and its antecedents [#10440](https://github.com/OpenRSI-Foundation/physics-commons/issues/10440), [#14321](https://github.com/OpenRSI-Foundation/physics-commons/issues/14321) on varying the metric. This result compares two specified metrics under a cover and proves the full time limit on every branched torus cover.
