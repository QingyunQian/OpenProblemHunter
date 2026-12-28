# A direct integral of chiral contact models with conserved internal rapidity

Equation (1) in relative rapidity is $o_r=a_r+g e^{-r/2}\chi F_r$ and $\partial_v F_r=-g e^{-r/2}\langle\chi,a_r\rangle-g^2 e^{-r}F_r/2$. The change has unit Jacobian. There are no r derivatives or transitions between fibers, so multiplication by each indicator of r commutes with the evolution. Each fiber is a frame-dependent model. The boost shifts r at fixed σ and therefore transports one such model to another.

## Statement and choice of particles

Here is an existence construction for [PC-15226](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15226). It uses one massless right-moving Dirac component and optionally a distinguishable massless left mover. Each carries an internal space $K=L^2(\mathbb R,dr)$ with boosts acting by translations. Thus there is one internal coordinate **per particle**, integrated over in the Born rule. There is no prescribed time direction, external velocity or transformed coupling parameter. The price is infinite internal multiplicity. This does not give a finite-multiplet electron-photon vertex.

The setting is the transport/contact model of [Lienert and Nickel](https://arxiv.org/abs/1502.00917). The half-weight obstruction for a constant spin matrix is discussed in [their creation model, section 6](https://arxiv.org/abs/1808.04192). See also [the fixed-sector electron-photon model](https://arxiv.org/abs/1906.03632). Here the two-particle boundary can actually lose or gain probability.

Use $u=t-x,\ v=t+x$ and active boosts $(u',v')=(e^{-\alpha}u,e^\alpha v)$. Write $F(u,v;r)$ in the one-particle sector. In the two-particle sector give the right mover coordinates $(u_R,v_R)$ and the left mover $(u_L,v_L)$. On spacelike configurations impose the free chiral Dirac equations
$$
\partial_{v_R}\Psi=\partial_{u_L}\Psi=0 .
$$
There are two components of the configuration domain. For $x_R<x_L$ write $\Psi=I(u_R,v_L;r,s)$, and for $x_R>x_L$ write it as $O(u_R,v_L;r,s)$. These orders are invariant for spacelike pairs. The characteristics meet at $(u_R,v_L)$. Accordingly $I,O$ are also the two collision traces. The spacetime coordinates of $F$ below are exactly that point, an interior argument in the lower sector.

## Boundary and source

Fix any real $g>0$ and normalized smooth compactly supported $\chi\in L^2(\mathbb R)$. Let
$$
A=SI,\qquad (SI)(r,s)=I(2r-s,r),\qquad
k(r)=g e^{-r/2},\qquad h_r(s)=\chi(s-r).
$$
The shear and interchange $S$ is unitary by its determinant and commutes with simultaneous label translation. It demonstrates that the internal labels need not be conserved at the contact. Impose
$$
\boxed{\quad O_r=A_r+k(r)h_rF_r,\qquad
\partial_vF_r=-k(r)\langle h_r,A_r\rangle_s-\tfrac12 k(r)^2 F_r .\quad}
\tag{1}
$$
Subscripts fix $r$ and the inner product is linear in the second entry. The second equation is a sourced right-moving Dirac equation since $2\partial_v=\partial_t+\partial_x$. In symmetric form its right side is $-k\langle h_r,A_r+O_r\rangle_s/2$. The trace relation and this source are at the same event. Outside coincidence the two-particle motion is free.

The local identity
$$
\partial_v|F_r|^2=\|A_r\|_s^2-\|O_r\|_s^2
\tag{2}
$$
follows by completing the square. Specifically the interference term is $-2k\operatorname{Re}(\overline{F_r}\langle h_r,A_r\rangle_s)$. The factor of two in null coordinates is important for converting this balance to equal-time current.

## Fixed-parameter Lorentz covariance

The active transformation at the transformed spacetime arguments is
$$
F'(u',v';r')=e^{\alpha/2}F(u,v;r'-\alpha),\quad
\Psi'(X'_R,X'_L;r',s')=\Psi(X_R,X_L;r'-\alpha,s'-\alpha).
$$
The second spin weight is the product of $e^{\alpha/2}$ and $e^{-\alpha/2}$. These transformations form a representation. Both internal factors act unitarily. At $r'=r+\alpha$ and $s'=s+\alpha$ the function $h_{r'}(s')$ is unchanged and $k(r')=e^{-\alpha/2}k(r)$. Thus the first equation has weight zero on both sides and the second has weight $-1/2$ on both sides. Neither $g$ nor $\chi$ nor $S$ changes. Spacetime translations act by pullback. In particular this is also consistent with translations of the collision event.

For comparison, with finite-dimensional unitary label representations a constant map $J$ from this single chiral component into the opposite-chirality pair trace would have to satisfy $U_2(\alpha)J=e^{\alpha/2}J U_1(\alpha)$. Taking operator norms forces $J=0$. Our map $F\mapsto k(r)h_r F_r$ is unbounded. The following argument deals with this directly and avoids assuming an everywhere bounded boundary matrix.

## Cauchy data, existence and unitarity

A spacelike Cauchy curve is a decreasing graph $v=b(u)$ meeting every null ray once. The directed chiral probability measures are $|du|$ for the right mover and $|dv|$ for the left mover, with the corresponding squared amplitudes and internal measures. This follows by contracting the currents $(1,\pm1)$ with the future surface element. In particular there is no extra factor of two in the product measure. In coordinates $(u_R,v_L)=(u,v)$ an incoming pair on the curve has $v>b(u)$, an outgoing pair has $v<b(u)$. The particles are distinguishable. Thus arbitrary square-integrable initial data consist precisely of
$$
F_0(u),\quad I(u,v)\ (v>b(u)),\quad O(u,v)\ (v<b(u)).
$$
The norm squared is the integral in $u$ of
$$
\|F_0(u)\|_K^2+\int_{b(u)}^\infty\|I(u,v)\|_{K\otimes K}^2dv+
\int_{-\infty}^{b(u)}\|O(u,v)\|_{K\otimes K}^2dv .
\tag{3}
$$

For each $u,r$ and $v\ge b=b(u)$ solve (1) exactly:
$$
F_r(v)=e^{-k^2(v-b)/2}F_{0,r}
-k\int_b^v e^{-k^2(v-w)/2}\langle h_r,A_r(w)\rangle_s\,dw .
$$
Compute $O$ by (1). For $v\le b$ instead solve with the given $O$:
$$
F_r(v)=e^{-k^2(b-v)/2}F_{0,r}
+k\int_v^b e^{-k^2(w-v)/2}\langle h_r,O_r(w)\rangle_s\,dw ,
\qquad I=S^{-1}(O-khF).
$$
These are stable in their respective directions. There is no exponentially growing backward inversion of a dissipative semigroup. Each formula gives the unique locally absolutely continuous solution at almost every $u,r$. Fubini and (2) on finite intervals give the outgoing square-integral bound by incoming norm plus initial norm, and the reversed bound on the past side. In particular $khF=O-A$ is square integrable in the trace variables where needed. Equations with $k^2F$ are understood locally in $r$ or fiberwise, not as bounded Hilbert-space equations.

Integrating (2) between $b(u)$ and any other Cauchy graph $\tilde b(u)$ proves (3) unchanged for each $u$ after label integration. Both orderings of the graphs work, even if they cross. Half-line estimates follow by monotone convergence of the flux integrals. Hence these formulas define global multi-time solutions with finite norms and unitary, composition-consistent Cauchy maps. Surjectivity follows by the same construction starting on the other curve and uniqueness. On parallel time slices strong continuity follows first for smooth compact data by translation continuity and the integrals over shrinking collision strips, then for all data by isometry. For the dense smooth class one may impose trace compatibility at the initial contact to obtain matching classical traces. For general data all boundary equalities are flux-trace equalities almost everywhere.

## Nontrivial transfer

Start on $t=0$ with a normalized compactly supported $F_0$ and no pair. On $t=T>0$ the graph changes from $-u$ to $2T-u$. The single-particle probability is exactly
$$
\int du\,dr\,e^{-2Tg^2e^{-r}}|F_0(u;r)|^2,
$$
strictly between zero and one. The missing probability is in the emitted pair. Conversely a packet in the incoming $h_r$ channel produces a nonzero single-particle component by the forward integral. This establishes creation and absorption with boosts acting on the state alone. No positivity-of-energy restriction, interacting vacuum sector or finite internal degeneracy is asserted.
