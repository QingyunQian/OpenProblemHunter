# PC-2455 · Multiple numerical disk branches and the dependence of aspect ratio on continuation

**Partial result.** Finite-grid evidence for multiple solutions and a reproducible branch-selection test. No global fold locations, continuum multiplicity or optimal flattening comparison are asserted.

The second pure-disk branch pointed out in review invalidates the claimed ordering. I withdraw the old fold and extreme-halo tables and the asserted large-weight laws, and replace them with explicitly seeded continuations at four resolutions.

Use the archived stationary nonrotating PolarQ1EVSolver at unit mass, outer radius 80, exterior Schwarzschild condition, radial stretch 2.5 and 24 quadrature points. The disk uses $E_0=.942,k=1.5$ and the optional isotropic halo has $E_0=.960,k=1.5$, weight one. The aspect is $\sqrt{2\langle z^2\rangle/\langle\rho^2\rangle}$ for the disk. Each row starts from a separately computed isotropic ball at .942 and $k=0$. The first path, Anderson depth 3, starts at 1.4778 and decreases. The second, depth 6, starts at 1.425 and increases. The halo paths traverse 1.2000 to 1.2012 and the reverse with depths 3 and 6 respectively. Pass the preceding solution as the next seed. The paths vary both seed history and mixing, so they do not isolate those effects.

| radial × angular | pure at 1.4778 down | pure up | halo at 1.2000 up | halo down |
|---|---:|---:|---:|---:|
|48×24|.60817|.60817|.43407|.43407|
|72×36|.60544|.60544|.36377|.41225|
|96×48|.60445|.25402|failed|failed|
|144×72|.60373|.60373|failed|failed|

At 72×36 the halo paths also yield .34838 and .42782 at **the same** 1.2012. At this latter parameter the depth-six values become .41976 and .41165 on refinement. At 96×48 the two pure values at 1.4778 have mass fluxes within $10^{-6}$ of unity and corrected GRV2 below .001. The aspect gap exceeds .35 despite residuals below $10^{-9}$. This is a strong numerical countercheck to a unique branch interpretation, without a validated existence theorem. The upper pure aspect moves by under .001 between the last two grids. The lower one is missed by this path on the finest grid. The reviewer gives a different finer path reaching .258. Failure to track a branch cannot establish a fold or nonexistence.

The log columns are radial size, halo weight, angular momentum parameter, depth, archived regularity flag, aspect, corrected GRV2, flux mass, inverse normalization and residual. Failures stop the path. The previous eigenvalue, logarithmic and invariant arguments are heuristics only. No part of Tables 4.3a, 4.3b or 4.5b is used as an estimate of a continuum extremum.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002455/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13795#issuecomment-8206813455) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/03f806769d223da84c3f4c4a382b49648377a39b/problems/gravitation/PC-002455-einstein-vlasov-halo-disk-convergence) · [Sources and checks](README.md)
