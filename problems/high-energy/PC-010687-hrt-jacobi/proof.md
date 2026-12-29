# Entanglement density from the normal curvature operator

Use AdS radius one and the Einstein area prescription. The answer is an integrated **matrix** focusing inequality. One must retain the normal connection, shear and the mixed-normal channel, even in a vacuum spacetime. There is also a strict gap between the resulting condition and the pointwise bulk NEC, demonstrated below in every dimension in the question.

## 1. Surface data and the test

Take a spacelike HRT surface $\Sigma$ of dimension $m=d-1$, with induced metric $h$, normal connection $D$, Lorentzian normal pairing $\langle\, , \,\rangle$ and vector second fundamental form $B$. Work on a smooth responding branch, with smooth disjoint boundary sources $f_i$ in the normal bundle of the entangling cut. Profiles can vary in direction as well as magnitude. We discuss branch changes separately. Use compact cuts or localized variations with the usual vanishing end flux at infinity. For noncompact regions one can keep an IR regulator and take the corresponding entropy-density limit.

For a tangent orthonormal frame $e_a$, define the symmetric curvature form
$$
 Q(U,V)=\sum_a\langle R(U,e_a)e_a,V\rangle+
 \sum_{ab}\langle B_{ab},U\rangle\langle B_{ab},V\rangle .
$$
The curvature convention gives $R(U,e)e=-U$ for a unit tangent $e$ and a normal $U$ in pure AdS. Write $Q^\sharp$ for its normal endomorphism. For every null normal $k$,
$$
 Q(k,k)=8\pi G\,T_{kk}+\sum_{ab}\langle B_{ab},k\rangle^2 .
$$
Indeed the missing normal trace in the Ricci contraction vanishes in a two-dimensional Lorentzian plane for null $k$, and extremality makes the last term the square of the shear.

Let $z$ be a geodesic defining coordinate of the ambient metric pulled back to $\Sigma$ near its conformal boundary. Extend it positively over the interior. Use physical orthonormal normal frames with smooth rescaled limits. Solve the linear surface problem
$$
 (D^aD_a+Q^\sharp)U_i=0,\qquad zU_i|_{z=0}=f_i. \tag{1}
$$
Here and below boundary coefficients refer to components in such frames. On a nondegenerate branch this is the Jacobi Poisson operator. At a zero mode take the solution given by the differentiable HRT branch, if it exists. A decaying zero mode pairs to zero in the response against every source admitting a solution, by Green's identity below.

Here are two equivalent bulk tests. The first requires just one solution of (1). Pick a smooth extension $F_1$ of $f_1$ in the rescaled frame, supported in a collar over a neighborhood disjoint from $\operatorname{supp}f_2$. For example, transport the components unchanged and multiply by a radial cutoff equal to one near zero. Put $W=F_1/z$. Then
$$
 \boxed{4G n_A(f_1,f_2)=
 \int_\Sigma [Q(W,U_2)+\langle D^aD_a W,U_2\rangle]\,dV_h.} \tag{2}
$$
The second gives a symmetric quadratic-form test. With $\phi=d\log z$ on $\Sigma$, write $D^\phi=D+\phi\,\mathrm{Id}$. Then
$$
 \boxed{4G n_A=
 \int_\Sigma\left[Q(U_1,U_2)
 +( |\phi|^2-\operatorname{div}_h\phi)\langle U_1,U_2\rangle
 -\langle D^\phi U_1,D^\phi U_2\rangle_h\right]\,dV_h .} \tag{3}
$$
The integrands are combined before removing the cutoff. Both tests use only the surface geometry and the ambient curvature there. The derivative terms transport the normal data. Section 3 separates out a pure curvature-weighted integral plus a reference propagation term and explains the need for that term.

**Condition.** For every HRT surface require the right hand side of (2), or equivalently (3), to be nonnegative on every disjoint pair of admissible outward normal profiles. This is an elliptic test of the unperturbed geometry with no entropy or neighboring areas as input. In the usual outward spacelike cone one can equivalently test the four off-diagonal kernels obtained by inserting unit sources in the two outward null rays at distinct boundary points, in the distributional sense. Indeed every outward field is a nonnegative combination of these rays, and point probes are recovered by nonnegative smooth approximations. If only spatial deformations in a fixed slice are allowed, restrict to that spatial direction. The condition is necessary and sufficient by the identities above.

## 2. Boundary normalization and proof

Linearizing zero mean curvature in the fixed ambient metric gives (1), the ordinary normal Jacobi equation. For its derivation see [Engelhardt and Fischetti, Appendix A](https://arxiv.org/pdf/1904.08423), especially (A.7), where a boundary term is left unevaluated. Here that term is essential.

Use the graph of the cut in Fefferman–Graham coordinates, with tangential reparametrizations removed. The embedding response to the second source on a neighborhood of the first has the form
$$
 \delta_2 X=z^d b_2+o(z^d),\qquad U_2=z^m b_2+o(z^m).
$$
To see the power, the leading radial normal graph equation is $\partial_z(z^{-m}\partial_z\delta X)$ with tangential second derivatives carrying coefficient $z^{-m}$. Its indicial roots are $0,m+1$. The metric and cut fix the lower-order coefficients recursively, including any resonant log coefficient. Thus their variations vanish off the source. Equivalently the normal-frame roots of (1) are $-1,m$. We use the ordinary differentiable asymptotically AdS expansion, including its differentiated remainder. The rescaled unit normal projection is the boundary normal projection to leading order.

At $z=\epsilon$ the outward canonical momentum in the first variation of area has leading derivative term $-z^{-m}\partial_z X$ with the boundary metric and cut volume understood. More explicitly the graph density is $z^{-m}$ times its compactified area density. Its radial velocity Hessian at the boundary is the boundary normal metric times cut volume, since $\partial_z X=0$ there. Varying its other arguments by $O(z^d)$ gives $o(1)$ after multiplication by $z^{-m}$. Hence the mixed response of the momentum is $-d\,b_2$ with that metric and volume. Varying the first source's continuation to the cutoff contributes zero in the limit, since the mixed displacement there is $O(z^d)$ and the background momentum is $O(z^{1-m})$. All local counterterm variations are contact terms, absent at separated supports. This proves
$$
 4G n_A=d\int_{\partial\Sigma}\langle f_1,b_2\rangle\,dV_{\partial\Sigma}. \tag{4}
$$

For (2) integrate the divergence of $\langle DW,U_2\rangle-\langle W,DU_2\rangle$. The leading outward conormal derivative is $-z\partial_z$, so on the source collar the two powers contribute $1+m=d$, after the boundary element $z^{1-m}$ is included. There is no other flux. This proves (2) and independence of $F_1$. Applying the same identity to $U_1,U_2$ instead gives reciprocity.

For (3), integrate by parts in the ordinary index form
$\langle DU_1,DU_2\rangle_h-Q(U_1,U_2)$ and add the divergence of $\phi^\sharp\langle U_1,U_2\rangle$. The result is the boundary flux
$\langle U_1,(D_\nu+\phi_\nu)U_2\rangle$.
At the second source the combination annihilates the growing leading power. At the first it gives $-(m+1)$ times the decaying power. Thus the negative of the modified form has integral (4). Expansion of the divergence gives precisely (3). This correction avoids using the bare on-shell index form with a moving conformal boundary.

## 3. Curvature weights and the vacuum channel

Here is a version separating a curvature integral from a scalar reference response. Assume a compactified surface with smooth asymptotics as above. Take a null frame $k,l$ with $\langle k,l\rangle=1$ and $Dk=\omega k$, $Dl=-\omega l$. Use an oriented, time-oriented normal bundle as furnished by the homology side and time orientation. On a frame cover one can also use (2) directly. In a smooth rescaled frame $|\omega|+|\operatorname{div}\omega|=O(z)$ since the connection one-form is bounded in compactified coordinates (the conformal connection change in the normal projection cancels the rescaling of the frame). Choose a smooth $c$ equal to $m$ near the boundary and satisfying $c>|\omega|^2+|\operatorname{div}\omega|$ everywhere. Let $P_1$ solve
$$
 (D^2-c)P_1=0,\qquad P_1=W+O(1).
$$
For an elementary construction solve for the bounded correction on $z\ge\epsilon$ with zero boundary data. The two scalar drift operators have uniformly negative zeroth-order coefficient and the right hand side $-(D^2-c)W$ is bounded by cancellation of the indicial power. The maximum principle, Dirichlet solvability and interior compactness give a bounded correction on exhaustion. Its physical first derivatives are bounded by interior estimates on balls of coordinate radius proportional to $z$. Uniqueness follows by comparison with arbitrarily small multiples of a positive supersolution growing as $z^{-1/2}$, obtained by adding a sufficiently large constant to that power.

Away from the support of $f_1$, $P_1$ and its physical first derivatives are $O(z^{m-\delta})$ on smaller collars for every small $\delta>0$. For detail, in a boundary coordinate ball centered at $y_0$ use the scalar barrier $z^p/(z^2+|y-y_0|^2)^p$, $p=m-\delta$, on a small half-ball. The frozen hyperbolic operator applied to this barrier is $[p(p-m+1)-m]$ times the barrier by hyperbolic inversion, strictly negative. Use orthonormal boundary coordinates at $y_0$. The scaled first and second derivatives divided by the barrier are uniformly bounded, so the sign persists on a small ball. To dominate the bounded solution on the curved side, one can instead use a barrier blowing up at **every** point of the perimeter, as follows. Integrate the same kernels centered at $y'$ in a small annulus of boundary points surrounding $y_0$, taking the lateral side of a cylinder through the middle of the annulus. There the integral grows at least as $z^{m-1-p}$ by integrating over $|y'-y|\le z$. The comparison applies to the exhaustion solutions, whose lower face has zero data here. The top face is controlled by increasing the constant. In the smaller central cylinder the integral is $O(z^p)$. Interior estimates give the derivative bound.

Let $W_2$ be the analogous elementary collar extension of $f_2$, with support disjoint from $W$. Then
$$
 4G n_A=\int_{\Sigma}(Q+c\langle\, , \,\rangle)(P_1,U_2)\,dV_h
 +\int_\Sigma\langle P_1,(D^2-c)W_2\rangle\,dV_h. \tag{5}
$$
Indeed this is the integrated flux of $(P_1,U_2-W_2)$ in the convention of (2). At the first source it gives (4). At the second the subtraction leaves a bounded response with bounded physical derivative, so the flux vanishes by the decay estimate with $\delta<1$. The integrals converge since $Q^\sharp+c\,\mathrm{Id}=O(z)$ in this collar. The second term is a reference contribution determined by scalar propagation alone. For same-ray probes $P_1$ and $(D^2-c)W_2$ lie in the same null line, so the second integral vanishes identically. For a plane in pure AdS take $c=m$ and a parallel frame. Then $Q^\sharp+c\,\mathrm{Id}=0$. At first order under a metric perturbation with parallel null probes, only the null-null component of the perturbed curvature form in the moving null frame enters. Shear squared is second order. The result is the familiar product of two scalar Poisson weights times $8\pi G T_{kk}$, giving the $2\pi$ normalization of [Khandker, Kundu and Li](https://arxiv.org/abs/1803.03997). In general opposite-ray propagation already contributes in vacuum. A stress-only formula vanishing for every profile in pure AdS would fail even for two disjoint spatial bumps on a plane.

For clarity, this last assertion follows directly from (4). For a plane in Poincaré AdS each embedding component solves $\partial_z^2 X-m z^{-1}\partial_z X+\Delta_y X=0$. Its positive kernel is proportional to $z^d/(z^2+|y-y'|^2)^{d-1}$ with normalization set by unit integral in $d-2$ variables. Thus off-source $b_2$ is a strictly positive convolution for a nonzero nonnegative spatial bump. The normal inner product makes the response zero for parallel null bumps but positive for parallel spatial bumps.

## 4. Where the shape Hessian exists

The problem defines a mixed second variation. At a change of dominant extremal surface this need not be a number. No single smooth-surface Hessian can describe a kink. Equations (2)–(4) apply on each differentiable responding branch, also for disconnected surfaces, with a sum over components. If the density is understood distributionally there is an additional interface test. For example let $a,b$ be the two renormalized areas crossing transversely in the two source parameters $s,t$, and $g=a-b$. Then
$$
 -\partial_s\partial_t\min(a,b)=
 \mathbf1_{g<0}(-a_{st})+\mathbf1_{g>0}(-b_{st})
 +\delta(g)g_sg_t .
$$
The first two terms are (2). The weight at the switch is determined by the difference of the first-variation conormal momenta on the two surfaces. Positivity additionally requires that measure to be nonnegative. This follows by differentiation of the minimum and applies locally to each two-phase interface. More generally one can take the negative weak derivative in $t$ of the selected surface's first-variation flux in $s$ wherever the area envelope is locally Lipschitz and the branch first variations exist almost everywhere. The criterion is positivity of the resulting distribution, including its singular part. A pointwise claim at a nondifferentiable cut would exceed the definition of $n_A$.

## 5. Strictness by an invisible NEC violation

We compare geometric implications in classical Einstein gravity with unrestricted matter stress, as in the question. Pointwise NEC implies the test by holographic SSA under the usual maximin assumptions ([Wall](https://arxiv.org/abs/1211.3494)). For the converse start from the maximally extended spherical AdS–Schwarzschild metric. In a black-hole interior patch it reads
$$
 g=-dr^2/a+a\,dt^2+r^2d\Omega_{d-1}^2,\qquad
 a=\mu r^{2-d}-1-r^2>0,\quad \mu>0.
$$
At a minimum of $r$ on a spacelike extremal surface, the tangent $(d-1)$-plane lies in a constant-$r$ slice. On that slice the eigenvalues of $\operatorname{Hess}_g r$ are $-a'/2$ once and $-a/r$ with multiplicity $d-1$. Consequently the largest possible tangent trace is
$$
 -a'/2-(d-2)a/r
 =-\tfrac{d-2}{2}\mu r^{1-d}+(d-2)/r+(d-1)r<0
$$
throughout $0<r<r_*$ for sufficiently small $r_*$ whenever $d\ge3$. Extremality identifies that trace with $\Delta_\Sigma r$, impossible at a minimum. In particular **every** smooth competing spacelike extremal surface with the usual compact homology boundary and no ends at a singularity stays out of this region. The minimum exists if such a surface enters the region, since it is compact after adjoining its anchors, where $r$ tends to infinity. Closed components obey the same argument. This direct trace barrier avoids any requirement of continuous deformation from the boundary. For the more general barrier framework see [Engelhardt and Wall](https://arxiv.org/abs/1312.3699).

Choose a smooth compactly supported function $u$ in an interior patch strictly inside $0<r<r_*$, and set $\tilde g=e^{2u}g$. For sufficiently small $C^1$ norm the strict trace inequality persists. Indeed the constant-$r$ slices and tangent planes are unchanged, and the compact support has a uniform margin for the maximum trace. The same minimum argument excludes **new** extremal competitors as well. Outside the support the geometry is identical, and conformal rescaling preserves the causal and spacelike homology constraints. Thus the full set of competing surfaces and their areas is unchanged for all cuts on either or both boundaries. All SSA inequalities, including phase transitions, persist.

At an interior point choose $du=0$ and $\nabla^2u(k,k)>0$ for some nonzero null $k$, for example a positive multiple of the square of a local coordinate with nonzero $k$-derivative, times a cutoff equal to one near the point. The multiple can be arbitrarily small. The conformal Ricci formula gives
$$
 \widetilde{\operatorname{Ric}}(k,k)=-(d-1)\nabla^2 u(k,k)<0 .
$$
The Einstein stress with the same cosmological constant is conserved by Bianchi and violates NEC there. This gives strict weakness even when testing *all* regions, without a linearization assumption. The example concerns the geometric diagnostic. It makes no claim of a unitary microscopic CFT realization of an arbitrarily prescribed NEC-violating stress tensor. Such a UV-completion requirement is separate from the Einstein and HRT hypotheses.
