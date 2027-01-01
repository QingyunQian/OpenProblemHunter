# Research session · PC-91706

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:30:50 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/4585.json) · PC-091706

Consider incompressible Euler flow in $\mathbb R^3$ with velocity decaying at infinity, axisymmetric without swirl. In cylindrical coordinates the velocity is $u_r e_r+u_z e_z$ and vorticity is $w(r,z,t)e_\theta$. Write $H=\{(r,z):r>0\}$, $M_i=\int_H r^i w\,dr\,dz$ for $i=0,2$, and $K=\tfrac12\int_{\mathbb R^3}|u|^2\,dx$. The vorticity evolves by
$$
\partial_t w+\partial_r(u_rw)+\partial_z(u_zw)=0.
$$

Use units in which $M_0=M_2=1$. For $\epsilon\downarrow0$, consider two families of nonnegative smooth initial vorticities, both supported in $(r-1)^2+z^2\le\epsilon^2$ and bounded by $C\epsilon^{-2}$ with $C$ fixed. Require their kinetic energies to agree exactly at each $\epsilon$. For either solution let $Z(t)$ be the least $s$ for which $\int_{H\cap\{z\le s\}} w(r,z,t)\,dr\,dz\ge 1/2$.

**Must every such pair satisfy**
$$
\limsup_{\epsilon\downarrow0}\ \limsup_{t\to\infty}
\frac{|Z^{(1)}_\epsilon(t)-Z^{(2)}_\epsilon(t)|}{t}=0?
$$
This tests the invariant dependence in [1, §4, Problem 1] for initially compact thin cores, without presuming convergence of either individual mean speed.

## 2027-01-01 18:37:18 UTC · Literature search and source inspection

```text
axisymmetric thin vortex ring speed mean invariant energy shift Euler Problem 1 2026 vortex rings traveling waves
site:github.com/OpenRSI-Foundation/physics-commons "PC-91706" solution
https://arxiv.org/abs/2602.20131
https://arxiv.org/abs/2611.32919
Global dynamics of a single vortex ring (https://arxiv.org/abs/2602.20131)
Y. Fukumoto, H.K. Moffatt / Physica D 237 (2008) 2210–2217 2211 (https://www.oca.eu/etc7/EE250/texts/ee250-published.pdf#page=411)
Leapfrogging vortex rings for the three-dimensional incompressible Euler equations (https://onlinelibrary.wiley.com/doi/10.1002/cpa.22199)
Steady ring-shaped vortex sheets (https://ems.press/journals/jems/articles/14299499)
Leapfrogging vortex rings for the three-dimensional incompressible Euler equations (https://onlinelibrary.wiley.com/doi/full/10.1002/cpa.22199)
Global dynamics of a single vortex ring (https://arxiv.science/abs/2602.20131)
Kinematic vari (https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1798-17.pdf#page=8)
Global time evolution of an axisymmetric vortex ring at low Reynolds numbers (https://pubs.aip.org/aip/pof/article-abstract/20/5/053103/964428/Global-time-evolution-of-an-axisymmetric-vortex?redirectedFrom
```

## 2027-01-01 19:24:44 UTC · Primary source terms

```text
https://arxiv.org/pdf/2602.20131
Problem 1, center, impulse, displacement, concentration
```

## 2027-01-01 19:28:20 UTC · Impulse-weighted transport

```text
Use (3+r²)z/4 as a mixed centroid. The residual after subtracting conserved energy is a two-point stream-kernel dilation with universal diagonal value in the ring limit. Use a smoothed median to bound axial leakage.
```

## 2027-01-01 19:28:20 UTC · Manuscript and verification notes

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

Checked the energy factor with the 3D volume element, cancellation of the radial and axial kinetic terms, and the half factor in symmetrization. The support assumption is radial only. No long-time interchange of limits or convergence of instantaneous median velocity is used.

## 2027-01-01 19:31:00 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:31:00 UTC · Scope after checks

Equal-energy mean speeds without assuming convergence of either speed, for rings satisfying an explicit concentration improvement and a radial support bound. The controlling virial identity is unconditional.

Checked the energy factor with the 3D volume element, cancellation of the radial and axial kinetic terms, and the half factor in symmetrization. The support assumption is radial only. No long-time interchange of limits or convergence of instantaneous median velocity is used.
