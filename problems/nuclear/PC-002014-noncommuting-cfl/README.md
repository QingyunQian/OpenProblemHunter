# PC-2014 · A numerical neutral gCFL point and a quantitative small-field exclusion test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002014/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13761#issuecomment-8233764226) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/80571a7c380d3924a29d6ae0509dd5d4c611e468/problems/nuclear/PC-002014-noncommuting-cfl)

**Partial result.** At $\mu=500$, $M_s^2/\mu=100$, $T=0.5$ MeV the neutral three-gap solve gives gaps $(3.56080,19.22832,26.45413)$ MeV. After the cutoff subtraction the color-1 curvature is about $-410.385$ MeV$^2$ in source units. With the stated numerical input inequalities, a contraction and Schur-complement estimate exclude a stable stationary field for $\|gA\|\le 10^{-8}$ MeV on this branch, including noncommuting fields.

Partial, model-specific obstruction. The implication from three explicit input inequalities is analytic. The inputs are numerical, without interval certification. This very small exclusion ball says nothing about stabilization at physically large fields or other branches.

The previous continuity test lacked a solved point and numerical radius. This revision solves the gap and neutrality equations, includes the quadratic subtraction, tests color susceptibility, cross-checks the spatial Hessian by direct free-energy differences and bounds motion of the neutral point.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B screen.py with njl.py in this directory. [Run output](screen.txt) includes quadrature, the independent potential curvature, scalar eigenvalues, fixed-center tests and rational checks of the contraction and curvature constants. The older audit and verify scripts refer to superseded versions.

## Sources

[K. Fukushima, hep-ph/0506080](https://arxiv.org/abs/hep-ph/0506080), especially Eqs. (1)–(8), (69), (73) and Fig. 14 for the conventions, subtraction and reference check. This calculation specifies its own finite-field extension.

Text and data CC BY 4.0. Code Apache-2.0.
