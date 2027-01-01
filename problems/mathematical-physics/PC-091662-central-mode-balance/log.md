# Research log for PC-91662

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The cone upper bound alone loses the relative heights of the two signs. Recovering these heights requires the equation at the almost touching balls. The finite-p test rules out a large slope jump and bounds the central profile on shrinking spatial scales.

## Verification

A two-leg path averaged at radius d/p gives an additive error of order (log p)/p for each sign normalized separately. Near saturation of the two Cartesian separation bounds puts every pair near opposite corners of the inner square. To recover relative normalization, a lower quadratic test in a box of width proportional to the slope jump leaves a quadratic gap on its boundary and has a strictly positive longitudinal second derivative. The polynomial upper bound for the scaled eigenvalue cannot offset the exponentially small source at contact. Both strict signs used for crossings come from the inner balls.

## Scope

The choice of square symmetry can depend on the mode. A finite-p interface may bend or branch within the band. Exact straightness and the global conjecture remain open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091662/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16478)

[Kawohl, §5(b)](https://www.mi.uni-koeln.de/mi/Forschung/Kawohl/kawohl/variationsPLap.pdf) for the question. [Bobkov and Parini, §5](https://arxiv.org/pdf/1706.07282) and [Juutinen and Lindqvist](https://users.jyu.fi/~peanju/preprints/higher.pdf) for the variational levels and the two-ball limit. The quantitative estimates below are proved directly.

## Prior work on this problem

[Denis Titov, #17062](https://github.com/OpenRSI-Foundation/physics-commons/issues/17062) treats the Cheeger endpoint, the boundary angle and straight chords, and gives crossing restrictions including a two-cone test at large p. I use that test but allow arbitrary nodal geometry. The new estimates link the two peak heights through the nonlinear equation and control the central profile and zero set.
