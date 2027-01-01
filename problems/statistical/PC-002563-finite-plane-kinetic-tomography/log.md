# Research log for PC-2563

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The construction takes the grazing-return mechanism in #16764 into a finite plane array. I checked the geometry, row inversion and first-return domination before testing recovery with a nonconservative drift. The argument is independent of the grid proof discussed in #16919.

## Verification

I checked the positive-speed weighting of the launch measure, the change of variables at speeds of order square root of time and competition from other planes. I verified the skew covariance elimination in the symmetric drag equation and evaluated reversal at the negated velocity. The auxiliary example uses nonsymmetric stiffness and noncommuting drag and diffusion. It checks the matrix reconstruction and quadratic rate by exact arithmetic, not the small-time asymptotics.

## Scope

The question allows a stated class. The force is affine, with no requirement of a conservative stiffness or isotropic temperature. The result is for exact frequencies in continuous time, including a right-hand limit at zero duration. The finite number of position tags does not imply a finite-sample guarantee.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002563/)

[Official PC-002563](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/128.json) · [#7269](https://github.com/OpenRSI-Foundation/physics-commons/issues/7269) · [#10879](https://github.com/OpenRSI-Foundation/physics-commons/issues/10879) · [#16764](https://github.com/OpenRSI-Foundation/physics-commons/issues/16764) · [Wong, ERL-M245, Eq. 36 and references](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1968/ERL-m-245.pdf) · [Da Costa and Pavliotis on reversal of stationary diffusions](https://arxiv.org/abs/2212.05125) · [Review of #10879](https://github.com/OpenRSI-Foundation/physics-commons/issues/16919)

## Prior work on this problem

Titov #7269 uses ballistic tails on rings. Chen #10879 treats periodic systems and refining grids. Kuang #16764 uses the grazing first-return coefficient in planar radial traps. I use that short-time mechanism, historically related to Longuet-Higgins and Wong, in a simultaneous finite array of intersecting planes. The covariance reconstruction, matrix identification and fixed-law nonidentifiability example give a distinct finite-geometry result. The review in #16919 concerns #10879. No grid-limit assertion from that work is needed.
