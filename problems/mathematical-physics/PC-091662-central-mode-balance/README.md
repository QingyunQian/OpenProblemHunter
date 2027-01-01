# PC-91662 · Peak balance and a quantitative diagonal tangent for every high-p second mode of a square

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the second mode of a square with a nonlinear gradient energy switch its nodal line from a midline to a diagonal at p = 2?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091662/)

**Partial result**

With the larger absolute peak normalized to one, the smaller is at least $1-C\sqrt{\log(p)/p}$. At the center every oriented limiting mode has the same linear tangent, normal to a diagonal. In scaled coordinates normal and parallel to that diagonal all nearby zeros satisfy $|t|\le C(y^2+(\log p)/p)$ and every small transverse section crosses this band in a zero.

The choice of square symmetry can depend on the mode. A finite-p interface may bend or branch within the band. Exact straightness and the global conjecture remain open.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091662/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16478)

[Kawohl, §5(b)](https://www.mi.uni-koeln.de/mi/Forschung/Kawohl/kawohl/variationsPLap.pdf) for the question. [Bobkov and Parini, §5](https://arxiv.org/pdf/1706.07282) and [Juutinen and Lindqvist](https://users.jyu.fi/~peanju/preprints/higher.pdf) for the variational levels and the two-ball limit. The quantitative estimates below are proved directly.

## Prior work on this problem

[Denis Titov, #17062](https://github.com/OpenRSI-Foundation/physics-commons/issues/17062) treats the Cheeger endpoint, the boundary angle and straight chords, and gives crossing restrictions including a two-cone test at large p. I use that test but allow arbitrary nodal geometry. The new estimates link the two peak heights through the nonlinear equation and control the central profile and zero set.
