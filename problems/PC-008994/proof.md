# Stationary generator bounds for an active wall at fixed particle number

The sign argument supplies no numerical neighborhood in interaction strength, activity or torque. General interacting loads still require the many-body generator. A sharp residual certificate can cost as much as resolving that problem.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9707#issuecomment-8112488750) identifies [Fantuzzi et al.](https://arxiv.org/abs/1512.05599) for the auxiliary-function method. The specialization is to the stated finite wall observable and its limiting sign.

## A finite-system prediction theorem

Consider a strip $[0,L]\times\mathbb T_A$ with periodic length $A$, normal reflection at the two backing surfaces and $N$ particles with orientation $\theta_i$ on a circle. Take the backward generator
$$
 {\cal L}=\sum_i (D\Delta_i+D_r\partial_{\theta_i}^2+
 b_i\cdot\nabla_i+\tau_i\partial_{\theta_i}),\qquad
 b_{ix}=v_i\cos\theta_i+\mu(\sum_{j\ne i}F_{ij,x}+F_l(x_i)-F_r(x_i)).
$$
$D,D_r,\mu>0$. The pair forces are reciprocal. The speeds, tangential drifts and torques may depend on the entire configuration, including neighbours and wall distances. Use bounded Lipschitz coefficients, for example smooth finite-range repulsions, known polar wall torque and soft forces of adjustable stiffness supported in disjoint left and right layers. The state is fixed by the geometry, particle number or mean interior calibration consistent with it, and microscopic parameters. No conditioning on measured contact profiles is required. With normal regulators $dK_i^l-dK_i^r$ in the position equation the compressive right pressure is
$$
 P=\frac{1}{A}\sum_i \left(\pi F_r(x_i)+\frac{\mathbb E_\pi K_i^r(1)}{\mu}\right).
$$
Here $\pi$ denotes the invariant law and regulators start at zero. This includes force on the backing surface. A microscopic wall couple is taken to exert no additional net normal force. Any extra specified force must enter the force budget.

Choose a smooth switch $h$, zero throughout the left layer, one throughout the right, varying only in an interior strip. Define the **known function of coordinates**
$$
 f=\frac{1}{A\mu}\left[
 \sum_i(Dh'(x_i)+h(x_i)v_i\cos\theta_i)
 +\mu\sum_{i<j}(h(x_i)-h(x_j))F_{ij,x}\right].
$$
Then, with $V$ the span of products of cosine modes in the confined coordinates and trigonometric modes in the periodic ones,
$$
 \boxed{ \quad P=\sup_{u\in V}\min_z(f+{\cal L}u)(z)
              =\inf_{u\in V}\max_z(f+{\cal L}u)(z).\quad } \tag{1}
$$
All extrema inside the formula are over *possible* configurations. No wall probability, wall force sample or near-wall pair distribution is an input. The diffusion and contact terms are the interior stresses averaged by $h'$, since the switch difference integrates $h'$ along a bond. The propulsion term still involves coordinates in the wall layer. The extremal calculation eliminates the need to know how they are distributed. This is an expensive many-body answer to the closure question.

## Proof and finite bounds

Apply stationary Itô to $\sum_i\int_0^{x_i}h(s)\,ds$. The left regulator and soft force vanish, the right contributions are exactly $-A\mu P$, and the other terms give $A\mu\pi f$. Thus $P=\pi f$. Since test functions have zero normal derivative, $\pi{\cal L}u=0$, proving the inequalities even at finite degree.

For clarity here are existence and approximation details for the box. Write ${\cal L}=B+b\cdot\nabla$ with $B$ the diagonal diffusion. On the little Hölder spaces of orders $2+\alpha$ with Neumann condition and $\alpha$ respectively ($0<\alpha<1$), $1-B$ is an isomorphism by even reflection to the torus and elliptic regularity. Little Hölder means closure of smooth functions in the indicated norm. Neumann makes each second-order mixed normal-tangential derivative vanish on the corresponding face, so the reflection works also at intersections. For the right-hand side only order $\alpha$ is needed. The first-order perturbation is compact between these spaces by the compact embedding and Lipschitz multiplication. Thus ${\cal L}$ has index zero. A Neumann harmonic function is constant by the strong maximum principle applied after reflection with bounded reflected drift (its normal component may jump). An invariant probability exists by compactness and the Feller property of the normally reflected Lipschitz diffusion, constructed with the interval reflection maps. It annihilates the range by Itô. Hence it specifies the single compatibility condition, and is unique by density of the target space in continuous functions. In particular there is a solution of
$$
 {\cal L}u=P-f
$$
unique up to a constant. Convolution of its even extension by product Fejér kernels converges together with all second derivatives uniformly. This proves (1), including for nonconservative angular interactions.

Here is one implementable hierarchy. At degree $m$ take a grid of covering radius $\delta$ and a real basis $e_j$. Bound the continuum maximum by the maximum over the grid plus
$$
 \delta\left({\rm Lip}(f)+\sum |c_j|{\rm Lip}({\cal L}e_j)\right),\qquad u=\sum c_j e_j.
$$
Use the opposite correction for the minimum. All constants can be upper estimates obtained from the force laws and frequency indices. Optimize either bound by linear programming using auxiliary absolute values. Re-evaluate any returned coefficients by outward bounds, with interval data at grid points if necessary. Even nonoptimal coefficients give certificates. Increase degree and reduce mesh together, retaining all earlier modes. For any tolerance a fixed finite approximant first suffices, then its fixed correction tends to zero. Thus the optimal intervals shrink to one point. Known bulk averages $m_a=\pi g_a$ can sharpen a finite bound by adding arbitrary multiples of $g_a-m_a$ to the residual, with absolute multiplier times uncertainty charged on both sides. They are optional.

## Response and an interacting sign test

For a stiffness or torque parameter $\lambda$, two certified intervals $[l_i,u_i]$ give the change in $[l_2-u_1,u_2-l_1]$. A common switch works for a family with common layer bounds. For differentiable coefficient families in the above norms,
$$
 P'=\pi(\partial_\lambda f+(\partial_\lambda{\cal L})u).
$$
Indeed the map $(u,P)\mapsto {\cal L}u-P$ with a fixed zero spatial mean on $u$ is invertible by the preceding range argument. Differentiate and integrate. For right stiffness the new drift contribution is $-\mu\sum_i(\partial_\lambda F_r)\partial_{x_i}u$, while for a torque it is $\sum_i(\partial_\lambda\tau_i)\partial_{\theta_i}u$. In particular a right wall can change the answer even if absent from the formula for $f$.

For a concrete prediction set $D=D_r=\mu=1$, no soft walls, common speed $v$, right torque $-\lambda w(x_i)\sin\theta_i$ with smooth $w\ge0$ nonzero supported near $L$, and pair repulsion $J F_{ij}$, for instance the negative gradient of a smooth decreasing radial bump below half the period. Use $h=x/L$, admissible without soft layers. At $J=0$ the one-body density at $v=0$ is
$$
 \frac{1}{2\pi A L}\big(1+\lambda a(x)\cos\theta+O(\lambda^2)\big),
 \qquad (1-\partial_x^2)a=w,\quad a'(0)=a'(L)=0.
$$
This follows by differentiating the stationary forward equation with zero normal flux, or testing against the Neumann Fourier basis. The resolvent is strictly positive. Because $h'$ is constant, at the origin
$$
 \partial_v\partial_\lambda P=\frac{N}{2AL}\int_0^L (x/L)a(x)\,dx>0.
$$
The inverse above varies analytically for the affine family near zero by the convergent inverse perturbation series. At $v=0$ positional dynamics are independent of torque for every $J$. Hence for **all sufficiently small positive** $J,v,\lambda$ the change $P(J,v,\lambda)-P(J,v,0)$ is strictly positive, by integrating the mixed derivative. This is a sign prediction in a genuinely interacting gas. At zero activity and zero interaction the same formula returns $ND/(\mu A L)$.

The pressure-balance identity and the failure of a generic active equation of state are prior results (see the references in the README). The additional content here is the convergent two-sided prediction and its response test. No low-order closure, uniform complexity in $N$, hard interparticle impacts or hydrodynamic solvent limit is assumed.
