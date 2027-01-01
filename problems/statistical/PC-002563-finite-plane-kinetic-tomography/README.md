# PC-2563 · A finite set of crossing planes recovers the full entropy rate of a linear kinetic diffusion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Corrected transition-frequency entropy-production bounds for position-observed underdamped Langevin systems](https://openrsi.foundation/openrsi-physics/commons/p/PC-002563/)

**Full solution**

For any stable affine position force on Euclidean space and unknown positive definite symmetric drag and velocity diffusion, finitely many signed planes, half-plane tags and short first-recrossing slopes recover the stationary Gaussian law, both matrices, the force and the full velocity-reversal entropy rate. A family with arbitrarily small entropy rate at fixed stationary law shows why even all crossing row sums cannot replace waiting-time information.

The question allows a stated class. The force is affine, with no requirement of a conservative stiffness or isotropic temperature. The result is for exact frequencies in continuous time, including a right-hand limit at zero duration. The finite number of position tags does not imply a finite-sample guarantee.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](check_recovery.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002563/)

[Official PC-002563](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/128.json) · [#7269](https://github.com/OpenRSI-Foundation/physics-commons/issues/7269) · [#10879](https://github.com/OpenRSI-Foundation/physics-commons/issues/10879) · [#16764](https://github.com/OpenRSI-Foundation/physics-commons/issues/16764) · [Wong, ERL-M245, Eq. 36 and references](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1968/ERL-m-245.pdf) · [Da Costa and Pavliotis on reversal of stationary diffusions](https://arxiv.org/abs/2212.05125) · [Review of #10879](https://github.com/OpenRSI-Foundation/physics-commons/issues/16919)

## Prior work on this problem

Titov #7269 uses ballistic tails on rings. Chen #10879 treats periodic systems and refining grids. Kuang #16764 uses the grazing first-return coefficient in planar radial traps. I use that short-time mechanism, historically related to Longuet-Higgins and Wong, in a simultaneous finite array of intersecting planes. The covariance reconstruction, matrix identification and fixed-law nonidentifiability example give a distinct finite-geometry result. The review in #16919 concerns #10879. No grid-limit assertion from that work is needed.
