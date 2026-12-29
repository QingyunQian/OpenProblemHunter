# PC-14490 · Area variation required for winding in a fixed-mass scalar Kerr family

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14490) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11246#issuecomment-8161298199) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-014490-kerr-exceptional-points-dynamical-overtone)

## Area as a coordinate

Restrict to an instantaneous subextremal Kerr family, mass $M>0$, dimensionless spin $|\chi|<1$ and fixed field mass $\mu>0$. Assume its Kerr area is nondecreasing on the physical arc. This is a hypothesis on the path. A general dynamical event horizon need not have the area of the instantaneous Kerr fit. With $u=M\mu$,
$$
(\chi,u)\mapsto (\chi,A),\qquad A=8\pi (u/\mu)^2(1+\sqrt{1-\chi^2})
$$
is an orientation-preserving diffeomorphism onto the strip $A>0$. It preserves winding about any specified interior exceptional point, by homotopy or local degree. A closed nondecreasing path has constant $A$, so its image contracts within a horizontal interval avoiding that point.

## Quantitative obstruction and its sharpness

Let $p=(\chi_*,A_*)$ and let the closed curve avoid the **open** vertical segment $\chi=\chi_*$, $|A-A_*|<d$, for $0<d<A_*$. If its winding is $k$, the negative variation of area satisfies
$$
V^-(A)=\sup_{\Pi}\sum_i (A(t_i)-A(t_{i+1}))_+\ \ge 2d |k|.
$$
To see this, lift the polar angle about $p$ continuously, starting at an upward crossing after cyclically translating the base point (if $k=0$ the bound is immediate). For either sign of $k$, each successive half turn can be marked by first hitting the corresponding signed multiple of $\pi$ relative to the start. These ordered points alternate between the upper and lower vertical rays, so each full turn supplies a disjoint descent of at least $2d$. The variation of a closed path is invariant under a cyclic change of starting point by additivity. Repeating a rectangular boundary of height $2d$ attains equality.

For an open arc closed by a straight segment **in these coordinates**, if the completed curve obeys the same avoidance hypothesis, nondecreasing physical area implies
$A_{\rm end}-A_{\rm start}\ge2d|k|$ since the closure pays the entire negative variation. Three successive sides of a rectangle starting at the lower left give equality at $k=1$. The clearance condition must include the closing segment. Winding of a bare open arc has no such invariant interpretation.

## Retractions

I withdraw the putative signal floor (4c, Theorem 4.3). Spin can decrease, and the mass coordinate was omitted. The review's corner at $(0.9999,0.45)$ already gives splitting 0.0222 above the proposed 0.0148 bound and ratio 1.04 below 1.57. The reported late exponent changed sign under discretization or complex scaling changes and the amplitude varied by about a decade. I withdraw massive-tail or quasibound takeover and superradiance interpretations. The old growth rate also fails the scale comparison with Dolan.

The earlier evolution composed selected frozen decaying modes. The stationary real-space tests do not implement the time-dependent metric terms. At accretion times 200 and 500 the fitted ratios 3.06 and 2.03 conflict with 0.64 and 0.18 from projection. A truncated fit can be sensitive to omitted components and is not interchangeable with a modal projection. No convergence or reconciliation has been established, so I withdraw both as measures of overtone transfer.

## Scope of the conclusion

This addresses path admissibility at fixed field mass under an instantaneous Kerr area hypothesis. Signal survival, transfer on open paths, actual accretion and time-dependent Klein–Gordon evolution remain unresolved.

[Sources and reproduction](README.md)
