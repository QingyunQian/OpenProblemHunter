# PC-9318 · Resolved three-body scattering branches and a finite-aperture bound on omitted core flux

**Partial result.** Numerical regular branches only. Completeness, a pointwise error for the full density, global support, the singularity classification and the shadow coefficient remain open.

The previous precision and occupancy claims are withdrawn. The new search credits the five added seeds, refines all roots in the four affected rows and supplies an independent core sweep. Shadow scaling is only a heuristic.

## What is summed

Use the normalized equal-mass Jacobi beam of the [previous convention](verify_all.py), $G=E=m_i=1$. The impact coordinates are the three components passed to integrate_orbit and the unit outgoing four-vector is $\Phi$. On a regular patch injectively mapped to the outgoing sphere, changing variables gives the density
$$
 |\det[\Phi,\partial_1\Phi,\partial_2\Phi,\partial_3\Phi]|^{-1}.
$$
Indeed the derivative columns are tangent, and adjoining the unit normal converts tangent volume to Cartesian volume. Add contributions on disjoint inverse patches. This identity does not count patches.

## Revised numerical test

The named targets and prior seeds are read directly from the archived C++ definitions. Add both B2 seeds and the B4, B5 and B6 seeds supplied in the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13648#issuecomment-8205228147). Draw 4800 log-uniform radii on [0.04,1] and 4800 uniform volume draws in the ball of radius 4.5 with uniform independent directions. For each target take the 40 closest hyperbolic outputs as further starts. Solve the tangent Newton system by adjoining the radial column, capping steps at 0.25. Deduplicate within impact distance 0.00001. Keep chord residuals below 0.00000002 and require a second computation below 0.00001. The latter halves the difference step, raises the launch factor from 200 to 1600 and tightens the relative tolerance. It evaluates at the same impact coordinate. The last column sums the absolute branch changes.

| target | retained | subtotal | variation |
|---|---:|---:|---:|
|B2|4|2.327612065|0.00000335|
|B4|5|25.50995746|0.0000846|
|B5|4|14.9125679|0.0000360|
|B6|3|80.36917937|0.000252|

The scan found no additional retained roots beyond the augmented list. Its 3571 classified hyperbolic outputs occupy 955 of 1440 cells in the squared first chiral amplitude and the two phases, with no symmetry copying. This replaces the old voxel claim. Neither occupied cells nor empty cells decide topological support. I withdraw the purported exhaustive classification. The shadow exponent −3 is at most a scaling hypothesis. There is no derived or validated shadow coefficient here.

## What accuracy can cover missed branches?

For any cap of opening $\epsilon$ the contribution of **all** initial conditions in $|b|<r$ to its mean density is at most
$$
 \frac{4\pi r^3/3}{2\pi(\epsilon-\sin\epsilon\cos\epsilon)}.
$$
The numerator is the volume of the entire source ball and pushforward cannot increase its total mass, even across a caustic. The denominator follows by integrating $4\pi\sin^2 t$. The same bound covers any missed subset of that core. Its order $(r/\epsilon)^3$ explains why it cannot certify the pointwise values. Nor does it control missing roots outside the core. The numerical variations above must never be used as error bars for the infinite sum.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009318/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13648#issuecomment-8205228147) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/2ed34a80af10df67cd45201d31977821101ded78/problems/nonlinear-dynamics/PC-009318-three-body-lagrange-beam-cross-section) · [Sources and checks](README.md)
