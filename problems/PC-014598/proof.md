# An intrinsic moment constraint and a sharp transport cost on the round sphere

The following result is for a specified continuum elastic sector. It separates the choice of background from a choice of core kinetics. The twelve sources enter the constraint itself. There is no free compensating disclination at infinity.

## A covariant elastic dual and its assumptions

Let $M=S_R^2$ with its round metric $g$, Gaussian curvature $K=R^{-2}$ and oriented area form. Write $q=\pi/3$, $s=q\sum_{a=1}^{12}\delta_{x_a}$ with invariant point masses. The Frank-angle density relative to the spin connection is $\rho=s-K$, since the circulation of bond angle relative to a parallel frame is the enclosed lattice rotation minus the Levi-Civita holonomy. In particular $\int s=4\pi=\int K$. The subtraction removes the zero harmonic, not the first harmonic.

Specify a linear incompatible-strain model by a symmetric strain $e$, energy $\tfrac12\int e:C:e$ with positive elastic tensor and compatibility
$$
 \nabla_i\nabla_j E^{ij}=\rho,\qquad
 E^{ij}=\epsilon^{ik}\epsilon^{jl} e_{kl}.
$$
This is the double-curl elastic model of prescribed Frank incompatibility, used here **as a constitutive choice** on the round surface. There is a global solution for every such source, for example $E=g\Delta^{-1}\rho$ with the zero mode omitted. Core smearing may be imposed. For isotropic coefficients the static dual follows by a multiplier $\chi$ for compatibility. If $C'$ denotes the rotated positive stiffness then minimization gives $C'E=\nabla\nabla\chi$, and the Airy equation is $\nabla_i\nabla_j[(C')^{-1}\nabla\nabla\chi]^{ij}=\rho$. This uses the spherical operators, not tangent-plane derivatives.

Equivalently introduce a canonical symmetric potential $A$, temporal multiplier $\phi$ and first-order action with density
$$
 E^{ij}(\dot A_{ij}-\nabla_i\nabla_j\phi)
 -\tfrac12 E:C':E-{\cal H}_B+\rho\phi-J^{ij} A_{ij}.
$$
For $\delta A=\nabla\nabla\alpha$, $\delta\phi=\dot\alpha$ the source identity is
$$
 \dot\rho+\nabla_i\nabla_jJ^{ij}=0 .
$$
A choice of gauge-invariant dynamics is to use the squared norm of the part of $A$ orthogonal to Hessians (a nonlocal projector). A local higher-derivative alternative uses the square of the curl of $\nabla^j A_{ij}-\nabla_i\mathrm{tr} A$, whose variation before the curl is $K\nabla_i\alpha$. A second invariant is the divergence of that same vector minus $K\mathrm{tr} A$. Neither choice asserts a microscopic phonon dispersion. The following tests involve only compatibility and the source action. A flat one-curl magnetic field cannot be carried over without checking its curvature commutator.

For a moving dislocation let $p$ be its Frank dipole, the quarter-turn of its Burgers vector in a consistent convention. Its symmetric current is the symmetrization of velocity times $p$. Glide therefore has zero trace. Climb allows trace. These statements assume covariant transport and no independent reservoir for Frank dipole on a fixed substrate. In particular they do not follow from Euler's formula alone.

## Exact selection rule

Write $n(x)=x/R$ for the unit embedding of the sphere. For each Cartesian component one has $\nabla_i\nabla_j n^\alpha=-K g_{ij} n^\alpha$ identically. For an integrated current $I=\int J\,dt$ this gives
$$
 q\sum_a(n(x_a')-n(x_a))=K\int_M n\,\mathrm{tr} I .
$$
The twelve background charges have not dropped out of the left side. In the glide case **a single charge cannot move with all the others fixed**. This holds in every initial arrangement, not just one with zero first harmonic.

There is also a converse at the level of real continuum currents. The traceless Hessian $D f=\nabla\nabla f-g\Delta f/2$ obeys
$$
 D^*D=\tfrac12\Delta(\Delta+2K)
$$
by commuting a covariant derivative through a gradient. Its kernel on the round sphere is exactly the constant and three first harmonics. If the charge count and the embedding sum agree, take $I=-D(D^*D)^{-1}\Delta\rho$, where here $\Delta\rho$ denotes the final minus initial source, not its Laplacian. This solves the continuity equation weakly. It need not be a current of short support or a quantized lattice move.

For a concrete collective motion let two of the twelve charges be antipodal and remain antipodal while they turn. At $x$ let the velocity be $v$, at $-x$ it is $-v$. Join the two by a great semicircle whose tangent at $x$ is perpendicular to $v$. The constant ambient vector $qv$ is tangent and parallel throughout this semicircle and perpendicular to its tangent. Use the line current obtained by symmetrizing it with the unit tangent along the oriented arc $x\to -x$. For every smooth $f$ the pairing with its Hessian is
$$
 q v\cdot\nabla f(-x)-q v\cdot\nabla f(x)=-\langle\dot\rho,f\rangle .
$$
This realizes glide-only collective transport. The other ten can remain fixed. The arc has length $\pi R$ and is a nonlocal operation. This example excludes total freezing as a consequence of the glide conservation law alone.

## Climb and radius

For one hop of geodesic length $a$ the total variation of the trace current must obey
$$
 \|\mathrm{tr} I\|_{\rm TV}\ge 2qR^2\sin(a/(2R))\sim q aR.
$$
A microscopic dipole of magnitude at most $p_0$ carried through total path length $L_{\rm tr}$ contributes at most $p_0 L_{\rm tr}$. The required transport length for $p_0$ of order $qa$ is therefore at least of order $R$. A stronger locality test follows by taking the component along the initial velocity. Within a disk of radius $r\ll R$ centered on the start the component of $n$ in that direction is at most $r/R$. For an endpoint along that geodesic the bound strengthens to $qR^3\sin(a/R)/r$ on the trace variation.

The linear cost can be attained in the continuum. For any closed path based at $x$ and a parallel transported vector $p$,
$$
 \int_{\rm path}\nabla^2 f(\dot x,p)\,dt
   =(\mathcal R_\Omega-I)p\cdot\nabla f(x),\qquad
 \Omega=\int_{\rm cap}K\,dS
$$
with orientation chosen consistently. A cap of opening angle $\theta$ with $2\pi(1-\cos\theta)=\pi/3$ can have any specified point on its rim. Its perimeter is $2\pi R\sin\theta$. The two singular values of $\mathcal R_\Omega-I$ are both one. Choose $p$ so that the right side is $-qv\cdot\nabla f(x)$ for the desired instantaneous velocity $v$. This is the exact weak source for motion of one charge. Integrating along its hop gives an integrated current with dipole-weighted length $2\pi R\sin\theta\,qa$. This construction uses a superposition of currents. The $\pi/3$ turn also matches the triangular set of Burgers orientations at the basepoint. It does not prove a quantized microscopic tunnelling matrix element.

For example, in a gapped virtual-string model with a lattice cutoff $a_0$, a length-$m$ process has $m$ hopping factors $t$, and $m-1$ energy denominators bounded below in modulus by $\Delta_d$. If the total number of paths of that order is at most $C z^m$ and $z|t|<\Delta_d$, the absolute sum starting at $m_0=\Omega(R/a_0)$ is bounded by
$$
 {C\Delta_d\over1-z|t|/\Delta_d}(z|t|/\Delta_d)^{m_0}.
$$
A single noninterfering allowed rim path with denominators also bounded above and length $O(R/a_0)$ has exponential order in $R/a_0$. Gaplessness, destructive phases or a size-dependent string tension can change this conclusion. The geometry bounds required transport, not its quantum weight.

## Why the meaning of curvature matters

For a triangulated **round substrate** the total Frank angle and integrated smooth curvature agree, but the measures do not. If instead the actual transport connection is that of a piecewise flat equilateral polyhedron with curvature only at its twelve vertices, a loop not hitting a core has holonomy $q$ times the net enclosed defect count. Empty caps then give zero, regardless of their area. A nearby second defect can replace a macroscopic rim, while a process that encircles its own emitting core needs a core boundary rule. One cannot use the round first-harmonic identity for that singular metric. Likewise, linearizing intrinsic scalar curvature rather than prescribing Frank incompatibility adds a curvature times trace term to the strain operator. These are distinct physical assumptions.

Thus there is a sharp selection rule, a collective counterexample to complete freezing and a matching climb cost in a specified spherical theory. A microscopic derivation of the current law and hopping amplitudes for a self-shaped crystal is still needed. See [curved tensor gauge theory](https://arxiv.org/abs/1807.00827), [elasticity with metric variables](https://arxiv.org/abs/2304.12242) and the [fracton review](https://arxiv.org/abs/2211.05130).
