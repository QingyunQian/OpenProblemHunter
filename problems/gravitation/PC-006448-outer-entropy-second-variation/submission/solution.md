# PC-6448 · Matching inner and outer collars for the quadratic deficit of time-symmetric outer entropy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Constructing an optimal time-symmetric fill-in for outer entropy](https://openrsi.foundation/openrsi-physics/commons/p/PC-006448/)

**Partial result**

For positive $H=\epsilon h$ and a round metric $\gamma_0$ perturbed by $o(\epsilon)$, the optimal separating area in the flat case has deficit $\frac{\epsilon^2}{2}\int h(-\Delta_{\gamma_0}+K_{\gamma_0})^{-1}h\,dA_0+o(\epsilon^2)$. The bounds match for arbitrary smooth positive $h$. I give explicit error orders and a lower construction for fixed nonspherical metrics, including the hyperbolic scalar-curvature bound.

The proof uses the corner version of the flat Riemannian Penrose inequality. It imposes no staticity assumption beyond a least separator. The exterior constructed for the bound is auxiliary and does not replace the exterior in the question.

## 1. Expansion

Write $A_*$ for the supremum of least separating areas, so the entropy is $A_* /(4G\hbar)$. For the two-sided statement use smooth compact fill-ins with minimal inner boundary, allowing disconnected horizons. One may also include fill-ins with other ends for which a smooth compact least separator exists, bounding a compact region with the prescribed sphere. Empty interiors count as zero when there is no inner end or horizon.

Let $\gamma_0$ be round of radius $r_0$, $h>0$ smooth and fixed, $H=\epsilon h$, and $\|\gamma-\gamma_0\|_{C^{4,\alpha}}\le d=o(\epsilon)$ in a fixed gauge, with smooth metrics and $0<\alpha<1$. Let $A=|\Sigma|_\gamma$, $A_0=4\pi r_0^2$ and $J_0=-\Delta_{\gamma_0}+r_0^{-2}$ with $\Delta=\operatorname{div}\nabla$. For the flat scalar-curvature bound I obtain
$$
 A_* = A -\frac{\epsilon^2}{2}\int_\Sigma h J_0^{-1}h\,dA_0
               +O(\epsilon^4+d^2).                                 \tag{1}
$$
The area $A$ is the actual prescribed area, including its perturbation. The formula handles nonconstant $h$ without symmetry. The regularity and attainment conditions on the separator are needed for the upper bound below.

## 2. Inner collar for fixed nonspherical data

More generally impose $R_g\ge-6\kappa$ with $\kappa=0$ or $L^{-2}$. Fix any smooth sphere metric $\gamma$ for which $J=-\Delta_\gamma+K_\gamma+3\kappa$ has positive first eigenvalue. Then $f=J^{-1}h>0$, by the maximum principle after division by a positive first eigenfunction. I claim
$$
 A_*\ge A-\frac{\epsilon^2}{2}\int_\Sigma h f\,dA_\gamma-O(\epsilon^4). \tag{2}
$$
For $0\le t\le1$ take
$$
 g=\epsilon^2 F^2dt^2+g_t,\qquad
 g_t=\exp\big[\epsilon^2 F h(t^2-1)/2\big]\gamma,\qquad
 F=(1+C\epsilon^2) f .
$$
For any such zero-shift collar let $B=\partial_tg_t/(2\epsilon F)$ and let $H_t$ be its trace, with normal toward increasing $t$. The area variation and scalar-curvature identities are
$$
 \partial_t\log dA_t=\epsilon F H_t,\quad
 R_g+6\kappa=\frac2F\left[(-\Delta_{g_t}+K_{g_t}+3\kappa)F
                       -\epsilon^{-1}\partial_t H_t\right]-|B|^2-H_t^2 .
 \tag{3}
$$
These follow from normal mean-curvature variation and the Gauss equation. Here $H_t=\epsilon th$, $|B|=O(\epsilon)$, and the bracket is $C\epsilon^2 h+O(\epsilon^2)$ with error constant uniform for $1\le1+C\epsilon^2\le2$. Fixing $C$ sufficiently large then $\epsilon$ sufficiently small gives the required bound. The inner sphere is totally geodesic and minimizes separating area by projection onto it, since the slice metrics increase. Its area gives (2) by expansion. This is a smooth compact fill-in with a minimal boundary. One can also reflect across $t=0$ since the metric is even there.

Applied near $\gamma_0$ with $\kappa=0$, the estimates are uniform and elliptic continuity gives $f=J_0^{-1}h+O(d)$ in $C^2$. The area measure has relative error $O(d)$. Since $\epsilon^2d\le(\epsilon^4+d^2)/2$, this proves the lower side of (1).

## 3. Auxiliary outer collar

For the matching upper bound choose $c>\max h$ and put
$$
 \sigma=\epsilon^2+d^2/\epsilon^2,\quad F=(1+C\sigma)J_0^{-1}(c-h)>0,
 \qquad h_t=(1-t)h+tc.
$$
Use the same form of metric as in (3), now starting from $\gamma$ and proceeding outward. Prescribe the area forms exactly by
$$
 dA_t=w_t\,dA_\gamma,\qquad
 w_t=\exp\left[\epsilon^2 F\big(th+t^2(c-h)/2\big)\right].
$$
Then $H_t=\epsilon h_t$. We want $g_1$ round and
$$
 g_t-\gamma_0=O(d+\epsilon^2),\qquad \partial_t g_t=O(d+\epsilon^2)
 \quad\text{in } C^2.                                               \tag{4}
$$
Here is a construction. Scale $\gamma_0$ to area $A_1=\int w_1dA_\gamma$, then pull it back to obtain the required final form $dA_1$. For details, linearly interpolate the target volume form to the scaled round one. Solve $\operatorname{div}_{\gamma_0} Z$ equal to minus their derivative density relative to $dA_0$, using the gradient of a mean-zero Poisson solution. Flow the time-dependent vector field $Z$ divided by the current interpolated density. Its pullback of that interpolated form stays equal to the target. Elliptic estimates and the flow equation give a diffeomorphism $O(d+\epsilon^2)$ from identity in $C^3$. Denote the resulting round metric by $g_1$. Now linearly interpolate $\gamma$ and $g_1$, multiplying the resulting metric pointwise by the ratio of the desired to its actual area form. In dimension two this realizes the prescribed area form with both endpoints unchanged and gives (4).

Consequently $|B|^2=O((d+\epsilon^2)^2/\epsilon^2)=O(\sigma)$. In (3) with $\kappa=0$ the bracket equals $C\sigma(c-h)+O(d+\epsilon^2)$. The constants are uniform while $1+C\sigma\le2$. Since $d+\epsilon^2=O(\sigma)$, choosing $C$ sufficiently large and then $\epsilon$ small gives $R_g\ge0$. The outer end is round of radius $r_1=\sqrt{A_1/(4\pi)}$ with mean curvature $\epsilon c$. Append the exterior Schwarzschild region of mass
$$
 m=\frac{r_1}{2}(1-r_1^2\epsilon^2 c^2/4).
$$
The joins at both spheres have matching metric and matching mean curvature with a common outward normal.

## 4. Universal upper comparison in the indicated class

Cut any competing fill-in at its least separating surface. In the compact minimal-boundary case such a surface exists by area minimization among separating boundaries, with the strictly mean-convex outer sphere as a barrier. In dimension three the minimizing boundary is smooth, and contact with a minimal boundary component allows that component itself by the maximum principle. Discard the far side. Glue on the auxiliary exterior, regardless of the original exterior used to specify the data.

The least surface stays outer minimizing. In the added region the coordinate projection back to $\Sigma$ is area nonincreasing on two-planes, because the tangential area forms increase pointwise, the transverse direction is orthogonal and the projection kills it. This remains true through the Schwarzschild part in the inherited angular coordinates. Equivalently, for a competitor crossing $\Sigma$ transversely, replace its exterior portion by the portion of $\Sigma$ lying inside the competitor. Each outgoing coordinate ray there must exit the enclosed region, so the replacement has no greater area. Round the resulting edges just inside with arbitrarily small area error. Approximation by transverse surfaces gives the general comparison.

The Riemannian Penrose inequality with corners now gives $a\le16\pi m^2$ for the least area $a$. The two disjoint seams are covered by the same smoothing argument as Proposition 3.1 and Appendix A of McCormick–Miao. In the double, smooth in disjoint neighborhoods of the seams, their reflections and the minimal boundary, preserving reflection symmetry. The negative scalar-curvature errors have vanishing critical norm as in that proof, summed over finitely many seams. The conformal correction gives nonnegative scalar curvature, uniform convergence and mass convergence. The reflected boundary remains minimal and the least enclosing areas converge by uniform comparison of metrics. Thus no corner rigidity assumption is required.

Finally,
$$
 \begin{aligned}
 16\pi m^2
 &=A_1(1-r_1^2\epsilon^2 c^2/4)^2\\
 &=A+\frac{\epsilon^2}{2}
 \left(\int(h+c)J_0^{-1}(c-h)\,dA_0-A_0r_0^2c^2\right)
    +O(\epsilon^4+d^2).
 \end{aligned}
$$
Here $\epsilon^2\sigma=\epsilon^4+d^2$. Self-adjointness cancels the mixed terms and $J_0^{-1}c=r_0^2c$ cancels the constant term. This proves (1). For constant $h$ the coefficient agrees with the Schwarzschild expression. For angular degree $l$ the quadratic penalty per squared $L^2$ norm is $r_0^2/[2(1+l(l+1))]$.

The construction determines a leading deficit and supplies nearly optimal fill-ins in the specified limit. It does not determine a smooth exact optimizer, a general hyperbolic upper bound, or the effect of nonattained separators at unrestricted ends.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006448/)

S. McCormick, [Bartnik mass survey](https://arxiv.org/pdf/2401.05128), Section 7.1, especially Theorem 7.1. S. McCormick and P. Miao, [On a Penrose-like inequality in dimensions less than eight](https://arxiv.org/pdf/1701.04805), Proposition 3.1 and Appendix A, for the corner inequality and the inner collar method. [Fill-ins with scalar curvature lower bounds and applications to positive mass theorems](https://link.springer.com/article/10.1007/s10455-024-09956-x) treats the hyperbolic setting. Here the lapse is chosen by an elliptic inverse and an exterior collar cancels its auxiliary constant-curvature endpoint contribution.

[Earlier statement challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/3501) distinguishes the geometry on the near and far sides of a least separator. The bounds here concern areas on the near side.
