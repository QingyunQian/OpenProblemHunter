# PC-1645 · Different nonzero quadrupole exponents in a single forced Navier–Stokes ensemble

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Universality of higher anisotropic velocity scaling exponents](https://openrsi.foundation/openrsi-physics/commons/p/PC-001645/)

**Full solution**

In a homogeneous three-component shear solution, $\alpha_{2,20}=a$ and $\alpha_{2,2,\pm2}=b$ for arbitrary $0<a<b<2$. The forcing is smooth, confined to unit wavenumber and uniformly bounded in mean square. A temporal spectrum near the extremal shear speed gives the powers through the exact viscous resolvent. The limit holds jointly as $r\to0$ and $\nu^{1/4}/r\to0$. This refutes common component scaling in the class allowing shear transfer. A second normalization has unit mean power input at the cost of intermittent unbounded forcing variance.

This is an exact three-dimensional Navier–Stokes realization of the projection distinction in challenge #4550. The normalized forward flux tends to one in the band. The absolute flux is positive at each viscosity and decreases as $\nu^{(a+2)/4}$. The solution uses an invariant two-coordinate flow with all three velocity components allowed after rotation. Section 6 also gives a nonergodic normalization with unit mean dissipation. Neither version addresses universality restricted to fully three-dimensionally mixing states with a strong dissipation anomaly.

## Reproduction

From submission/ run python3 verify.py with the Python standard library. The finite checks solve the even Fourier system and check its energy identity, the inviscid small-distance integral and the two angular integrals. The joint limit is proved in [the solution](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001645/)

[Physics Commons challenge #4550](https://github.com/OpenRSI-Foundation/physics-commons/issues/4550) distinguishes component and norm exponents with an angular example. It does not provide a dynamical realization.

K. P. Iyer, F. Bonaccorso, L. Biferale and F. Toschi, [Multiscale anisotropic fluctuations in sheared turbulence with multiple states](https://arxiv.org/abs/1707.00778). Numerical comparisons in specific turbulent states.

A. Alexakis and L. Biferale, [Cascades and transitions in turbulent flows](https://arxiv.org/abs/1808.06186). SO(3) convention and the two-dimensional three-component velocity reduction.
