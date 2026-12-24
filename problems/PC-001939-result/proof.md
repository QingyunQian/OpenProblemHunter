# Geometry-conditioned complex power bounds with exact strict gaps in Maxwell stacks

A finite fabrication grid with two phases and support connectivity. The strict examples use exact continuous Maxwell propagation between planar interfaces.

Use a geometry-indexed sum of field moment cones and impose complex power constraints separately before summing. At normal incidence in a binary eight-cell stack the allowed reflected power is bounded by $`9/25`$, while even a width-compliant layout without the support rule attains $`225/289`$. A second stack isolates the effect of minimum width.

## Rule and power relaxation

Tile a finite design window by congruent closed cells with nonoverlapping interiors, assigning a binary material label per cell. Adjacency means sharing a full face. For both phases require every maximal monochromatic run along every coordinate grid line to contain at least $`m`$ cells, including runs at the edges. Thus this is an axial linewidth and spacing specification in the window. Every material component must meet a prescribed support set of cells. Empty material is allowed. Generate accepted words by run tests and a flood fill from occupied support cells. These tests are exact for this definition.

For a discretized frequency-domain Maxwell problem use its polarization equation on occupied cells $`A_g p=b_g`$ after eliminating the exterior by the outgoing Green operator, with other polarizations zero. In each accepted geometry $`g`$, complex work identities include

```math
p^*D(A_gp-b_g)=0
```

for cell selectors $`D`$. They equate both real and reactive balances after a common frequency normalization. They hold as well for arbitrary fixed test matrices $`D`$ by the field equation. One can use just selectors, add weighted tests or use full local field propagation as below. Lift $`(1,p)(1,p)^*`$ to a PSD matrix $`X_g`$ and impose both real and imaginary parts linearly on this matrix. Sum its upper-left entry over geometries to one. Maximize $`\sum_g\operatorname{tr}(F_g X_g)`$ for the homogenized quadratic objective, including incident offsets.

Every allowed field gives a feasible rank-one point in its own block and zeros elsewhere. Removing fabrication restrictions keeps every such block and can only increase the optimum. At fixed discretization the strongest version can include $`(A_gp-b_g)(A_gp-b_g)^*=0`$ in moments, which enforces the field equation on the range of the lift. The test below instead uses local complex flux conservation in a wave basis. It has no volume discretization error.

## Two exact optical tests

Use laterally infinite planar cells of thickness $`\lambda_0/8`$, relative permeability one, vacuum or index two lossless dielectric, vacuum exterior. Illuminate from the left at normal incidence with unit electric amplitude, no incoming wave on the right. Objective is reflected power fraction. Use magnetic field in vacuum-admittance units. In each homogeneous layer the right-to-left transfer on $`(E,H)`$ has matrix

```math
T_n=\begin{pmatrix}\cos\delta&i\sin\delta/n\\ in\sin\delta&\cos\delta\end{pmatrix},\qquad\delta=n\pi/4.
```

This follows from forward and backward plane waves with time convention $`e^{i\omega t}`$. At interfaces the two tangential fields are continuous. One has $`T_n^*JT_n=J`$ for $`J`$ with off-diagonal entries one and diagonal zero, expressing real flux conservation.

For a power-only certificate per geometry start with right boundary moment $`u(1,1)^T(1,1)`$ for nonnegative transmitted intensity $`u`$. Propagate this local coherency matrix by $`Y\mapsto T_n Y T_n^*`$ for each successive layer from right to left. These are linear PSD moment equalities conserving flux and resolving both field intensities and their complex cross moment. At the input read incident and reflected powers by testing with $`(1,\pm1)/2`$. Sum the incident powers to one across allowed blocks. In particular every feasible branch has reflected power equal to its incident power times

```math
R=\frac{|a-b|^2}{|a+b|^2},\qquad (a,b)^T=T_{\rm stack}(1,1)^T.
```

The denominator is nonzero by flux. This proves the bound directly within a conservation-law lift. Flux alone without propagation would lose the phase information. The same relaxation is used for all layout lists.

Take the support to be the first cell. A material run must then be a prefix. Terminal vacuum has no effect on reflectance. Since $`T_2^2=-I`$, even lengths reflect zero and odd lengths give $`9/25`$. With eight cells and $`m=2`$ the best is $`9/25`$, attained by length three. Removing connectivity permits the width-compliant sequence of three dielectric, two vacuum and three dielectric cells. Up to a global sign the product is $`T_2 T_1^2 T_2`$, sending $`(1,1)`$ to a vector proportional to $`(1/4,4)`$. Thus it reflects $`225/289`$ even before any relaxation gap.

With four cells and $`m=2`$ the only supported material lengths are zero, two and four, so the bound is zero. Relaxing width alone admits a single supported cell and hence $`9/25`$. Both restrictions can therefore matter strictly.

## Context and sources

Background on electromagnetic bounds and polynomial strengthening includes 2109.05667, 2502.09821 and 2504.10469. I add an explicit two-phase width convention, connected-component disjunction and analytic Maxwell gaps. No prior submission was found for this problem.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1939) · [arXiv 2109.05667](https://arxiv.org/abs/2109.05667) · [arXiv 2502.09821](https://arxiv.org/abs/2502.09821) · [arXiv 2504.10469](https://arxiv.org/abs/2504.10469)
