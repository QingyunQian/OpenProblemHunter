# PC-91706 · A mixed centroid virial with universal speed correction under logarithmically small leakage

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can two thin Euler vortex rings with identical circulation, impulse and energy retain different mean speeds?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091706/)

**Partial result**

For rings remaining in a fixed radial annulus with all but o(1/|log ε|) circulation in a ball of radius o(1/|log ε|) uniformly in time, the median speed differs from K/(2π)+3/(8π) by o(1) in the specified limsup sense. Axial support may grow without bound. A two-point virial cancels the microscopic angular dependence.

I do not derive the improved leakage or radial confinement from the prescribed initial data. A leakage of order exactly 1/|log ε| can affect the order-one correction in these estimates.

## Exact cancellation

Use the conventions in the question. All integrals of vorticity are in $dr\,dz$. Put $P_i=\int z r^i w$ and $P=(3P_0+P_2)/4$. Write $R=\int r u_r^2$, $Z_2=\int r u_z^2$, so $K=\pi(R+Z_2)$. Transport, $w=\partial_z u_r-\partial_r u_z$ and $\partial_r(ru_r)=-r\partial_z u_z$ give
$$
P_0'=\int u_z w,\qquad
P_2'=\int (2rz u_r+r^2 u_z)w=2 Z_2-R,\qquad
\int r^2 u_z w=Z_2 .
$$
Indeed the $\partial_z u_r$ term in the last integral gives $\int u_r\partial_r(r^2u_r)-\int r u_r^2=0$ after integrating by parts. The two terms from $2rz u_r$ give $-R$ and $Z_2$ respectively. Boundary terms vanish by axis regularity and far-field decay. Consequently
$$
P'=K/(2\pi)+3B/4,\qquad
B=\int [2rz u_r+(1-r^2)u_z]w .
$$

For $x=(r,z),y=(s,h)$ the axisymmetric stream kernel is
$$
G(x,y)=\frac{rs}{4\pi}\int_{-\pi}^{\pi}
\frac{\cos\theta\,d\theta}{\sqrt{|x-y|^2+2rs(1-\cos\theta)}} .
$$
This follows by integrating the three-dimensional Newton kernel against the azimuthal unit vectors and multiplying the vector potential by $r$. Thus $(u_r,u_z)=r^{-1}(-\partial_z,\partial_r)\int G w$. By symmetry
$$
B=\tfrac12\iint (\mathcal D_x+\mathcal D_y)G\, w(x)w(y),\qquad
\mathcal D_x=(1/r-r)\partial_r-2z\partial_z .
$$
The axial coordinates enter only by their difference after symmetrization.

## Quantitative core estimate

Assume $0<c\le r\le C$ on the support uniformly, and a ball of radius $\delta$ containing mass $1-\eta$ or more at each time. Assume $(\delta+\eta)(1+|\log\epsilon|)\to0$. Its center radius is $1+O(\delta+\eta)$ by $M_2=M_0=1$. The transported scalar $w/r$ gives $\|w\|_\infty\le C'\epsilon^{-2}$. Thus for every $x$,
$$
\int (1+\log_+(1/|x-y|))w(y)\,dy=O(1+|\log\epsilon|)=O(L)
$$
by splitting at $\epsilon$.

Set $d=|x-y|$ and $q=d/\sqrt{rs}$. Write $G=\sqrt{rs}\,F(q)/(2\pi)$. From the angular integral, $F=\log(1/q)+O(1)$ and $qF'(q)\to-1$ as $q\downarrow0$. For the first estimate replace $2(1-\cos\theta)$ by $\theta^2$ and the numerator by one on $[0,1]$, with integrable error $O(\theta)$. For the derivative scale $\theta=qv$ and dominate by $C(1+v^2)^{-3/2}$. Away from zero $F,qF'$ are bounded. The joint derivative of $\log d$ is bounded on the annulus by Lipschitz continuity of the vector field. In the core it equals $-2+O(\delta+\eta)$ since its Jacobian there is $-2I+O(\delta+\eta)$. The joint derivative of $\log\sqrt{rs}$ is $O(\delta+\eta)$ there. Hence on core pairs
$$
(\mathcal D_x+\mathcal D_y)G
=1/\pi+o(1)+O((\delta+\eta)(1+\log_+(1/d))).
$$
On all other pairs its absolute value is at most $C(1+\log_+(1/d))$. The integrated error is $o(1)+O((\delta+\eta)L)$, so $B=1/(2\pi)+o(1)$ uniformly. This cancellation does not require circular core cross sections.

## Controlling the median despite possible long tails

Let $a(t)$ solve $\int\tanh(z-a)w=0$. Monotonicity gives uniqueness and $a$ lies within $O(\delta+\eta)$ of the ball's axial center by boundedness of the exterior contribution. Its implicit derivative denominator is bounded below. For any smooth probe $f$ whose first and second derivatives are bounded on the annulus, the transport integral $\int\nabla f\cdot u\,w$ is $O(L)$ with constants depending on these bounds. Indeed symmetrize the kernel as above with vector field $(f_z/r,-f_r/r)$. Boundedness and Lipschitz continuity bound the joint derivatives of $\log\sqrt{rs}$ and $\log d$. If the gradient is zero throughout the core, core pairs give zero and the bound improves to $O(\eta L)$. Applying the first bound to the shifted hyperbolic tangent gives $|a'|=O(L)$.

Choose a smooth nonnegative function $b$ zero on $[-1/2,1/2]$, equal to $|z|$ for $|z|\ge1$ with bounded first two derivatives. The derivative of $\int b(z-a) w$ is $O(\eta L)$ by the improved estimate, including the moving-center term supported away from the core. Its initial value is bounded. Since the mixed weight $(3+r^2)/4$ has integral one against $w$ and is bounded on the annulus,
$$
|P(t)-Z(t)|\le C(1+\eta Lt).
$$
Here $Z(t)$ is in the axial projection of the core. Integrating the virial now gives the stated conclusion in the required order of limits. The unresolved threshold is visible both in this moving-center estimate and in the logarithmic term in the kernel.

## Prior work on this problem

None

## Sources

[Official statement for PC-91706](https://openrsi.foundation/openrsi-physics/commons/p/PC-091706/)

- [Guo, Jeong and Zhao, Section 4, Problem 1](https://arxiv.org/pdf/2602.20131)
