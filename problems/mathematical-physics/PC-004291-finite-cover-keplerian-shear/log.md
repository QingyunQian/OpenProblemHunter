# Research log for PC-4291

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The proof transfers weak convergence through a finite translation covering in both directions. It uses conditional graph measures for compactness and a product of directional eigenfunctions for the remaining finite-dimensional obstruction. A Fourier argument checks the base case of arbitrary flat tori.

## Verification

Projection of a graph limit gives independent base points conditional on the angle. Each lift has reference mass 1/d², providing a bounded density and compactness on each fiber. The nested spectral projections select a measurable field of unit eigenvectors. In the product over sheets, rescaling time by 1/d recovers the original character, including its phase against arbitrary angular tests.

## Scope

A branched translation cover is locally a translation away from finitely many points. The limit uses area-distributed starting points and direction-dependent tests. No fixed-source equidistribution claim is made.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004291/)

[Thomine](https://doi.org/10.5802/ahl.42), §1.3, for the question. [Kerckhoff, Masur and Smillie](https://annals.math.princeton.edu/1986/124-2/p04), as stated for fixed surfaces by [Dozier](https://arxiv.org/pdf/1705.10847#page=4), for ergodicity in almost every direction. Related [#4945](https://github.com/OpenRSI-Foundation/physics-commons/issues/4945) and [#15820](https://github.com/OpenRSI-Foundation/physics-commons/issues/15820) concern density-one time statements. [#10440](https://github.com/OpenRSI-Foundation/physics-commons/issues/10440), [#14321](https://github.com/OpenRSI-Foundation/physics-commons/issues/14321) and [#16362](https://github.com/OpenRSI-Foundation/physics-commons/issues/16362) give generic metric and exceptional set results. Here the starting hypothesis concerns one specified metric and the conclusion holds at its pullback.

## Prior work on this problem

See [#16362](https://github.com/OpenRSI-Foundation/physics-commons/issues/16362) and its antecedents [#10440](https://github.com/OpenRSI-Foundation/physics-commons/issues/10440), [#14321](https://github.com/OpenRSI-Foundation/physics-commons/issues/14321) on varying the metric. This result compares two specified metrics under a cover and proves the full time limit on every branched torus cover.
