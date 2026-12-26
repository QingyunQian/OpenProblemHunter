# Exact control at fixed nonzero magnetic period

**Yes.** Use the relative open cut neighborhood and the control regularity (1.5) of [Rissel, Theorem 1.2](https://arxiv.org/pdf/2306.03712). The construction addresses Problem 1.4 there. The projections need only be **equal**. We prescribe the magnetic harmonic coefficient throughout, even during the large velocity excursion.

The main estimate is a bounded two-endpoint solver for two curl transports with *different* nearby characteristic velocities. Replacing both flows by the reference flow in a highest-order Hölder estimate could lose a derivative. Instead we blend solutions on the actual characteristics. The nonlocal part of the resulting error gains one spatial derivative, so we can correct that part on the reference flow.

## Geometry and variables

Let $`H`$ be harmonic with traces 1 on the inner and 0 on the outer wall, $`J\nabla a=(-a_y,a_x)`$, $`h=J\nabla H`$. Put

```math
P=\Delta_D^{-1},\qquad K=J\nabla P ,
```

with zero Dirichlet values on both walls. A tangent divergence-free field of curl $`q`$ has the unique form $`c h+Kq`$. Indeed its stream exists by zero flux around the hole, and the difference of the two constant traces, inner minus outer, is $`c`$. Also $`Kq\perp h`$ by integration by parts. We use $`\operatorname{curl}v=\partial_1v_2-\partial_2v_1`$.

In the actuator take a smooth embedded strip $`(-2,2)\times[0,1]`$ running between walls. One can first take a simple smooth arc transverse at both ends in the relative open neighborhood of the cut, and thicken it. We will use compactly nested narrower strips, allowing contact with both walls. Two facts will be useful.

* Any scalar $`f`$ supported in a narrower strip can be realized as the curl of a force supported in the strip, bounded at the same spatial Hölder order. In oriented coordinates $`(s,r)`$ write $`f\,dA=b_1(s,r)\,ds\wedge dr`$ and use the one-form $`-(\int_0^r b_1(s,v)\,dv)\,ds`$, extended by zero at the sides.
* The period of the force can be adjusted freely by a closed form $`\zeta(s)\,ds`$ supported in the strip, with $`\int\zeta=1`$. Its integral on a wall is $`\pm1`$. These are forces in the velocity equation, with no solenoidality constraint.

The harmonic field $`h`$ never vanishes. Hopf's lemma fixes nonzero normal derivatives on the walls. The total boundary winding of $`\nabla H`$ is zero (the two orientations cancel), whereas any interior critical point of a nonconstant harmonic function has strictly negative index by the local holomorphic representation. Hence there are none. The levels are circles, by flowing between them with $`\nabla H/|\nabla H|^2`$. Consequently every $`h`$ orbit meets a narrower open strip, in uniformly bounded forward time by compactness.

On $`0\le t\le1`$ take $`V=\lambda(t)h`$, with $`\lambda`$ smooth, zero near the endpoints, and a sufficiently large integrated forward sweep in the middle. There is a smooth $`\chi(t,x)`$ equal to one near $`t=0`$, zero near $`t=1`$, with

```math
d=(\partial_t+V\cdot\nabla)\chi
```

supported in the narrow strip and away from the endpoint times. Indeed take a nonnegative smooth function supported there in space and time with positive integral on every reference path (choose the sweep inside its time plateau). Along each path subtract its cumulative integral divided by the full path integral from one. This gives the smooth cutoff, including on the walls.

First solve for sufficiently small endpoints on this fixed interval. Write

```math
u=V+c(t)h+K w,\qquad B=b h+K j ,
```

with the prescribed common $`b`$ and a small smooth interpolation $`c`$ of the endpoint velocity coefficients, flat near the two ends. Put $`q_\pm=w\pm j`$, $`z^\pm=u\pm B`$. The endpoint values of $`q`$ are prescribed. Curling the two Elsasser equations gives

```math
(\partial_t+z^\mp\cdot\nabla)q_\pm+Q(z^\mp,z^\pm)=f\pm\Delta g ,
\qquad
Q(a,v)=\sum_i(\partial_1a_i\partial_i v_2-\partial_2a_i\partial_i v_1).
```

Here $`f`$ is the velocity force curl and $`G=J\nabla g`$ with $`g=0`$ on both walls. For solenoidal planar fields $`Q`$ is antisymmetric, by polarizing $`Q(a,a)=0`$. Thus for $`v^\pm=z^\pm-V`$ the extra terms are

```math
(Aq)_\pm=\pm 2 Q(V,Kj),\qquad Q(v^\mp,v^\pm),
```

respectively linear and quadratic. We used $`Q(V,bh)=0`$.

## A uniform linear solver

Set $`k=m-1\ge1`$. Use $`X_r`$ for functions bounded in spatial $`C^{r,\alpha}`$ on the interval, continuous in each $`C^{r,\beta}`$ for $`0<\beta<\alpha`$, with the supremum $`C^{r,\alpha}`$ norm. Use componentwise norms for pairs. Let $`a_\pm`$ be given tangent solenoidal fields within $`\delta`$ of $`V`$ in $`X_{k+1}`$. Define

```math
(L_a q)_\pm=(\partial_t+a_\pm\cdot\nabla)q_\pm+(Aq)_\pm,
\qquad L_0=L_{(V,V)},\qquad \mathcal C(f,g)_\pm=f\pm\Delta g .
```


**Claim.** For all sufficiently small $`\delta`$, one can solve

```math
L_a q=R+\mathcal C(f,g),\qquad q(0)=q^0,\quad q(1)=q^1
```

with $`f,g`$ supported in the strip, $`g`$ zero on the walls, and

```math
\|q\|_{X_k}+\|f\|_{X_k}+\|g\|_{X_{k+2}}
\le C M,\qquad
M=\|R\|_{X_k}+\|q^0\|_{k,\alpha}+\|q^1\|_{k,\alpha}.
```

The solver below is linear in the three inputs for fixed $`a`$.

**Transport bounds.** $`A`$ is bounded on $`X_r`$ for $`r=k,k+1`$ by the Dirichlet Schauder estimate. For a single initial or terminal condition the equation $`L_a y=R`$ has bound $`C(\|y^{\rm end}\|_{k,\alpha}+\|R\|_{X_k})`$. Integrate $`R-Ay`$ along the two respective flows, which have uniformly bounded spatial $`C^{k+1,\alpha}`$ norms by differentiation of their ODEs. Composition is bounded at order $`k`$. Iterating this integral equation gives the factorial bound $`C^n/n!`$ on the iterated Volterra operator in either direction. One can take the integrals pointwise with spatial differentiation through order $`k`$ and bound the Hölder seminorm by differences. This avoids assuming strong continuity of translations in the top Hölder norm. The same argument works for $`L_0`$ at order $`k+1`$.

**First blend.** Take the forward and backward solutions $`y^0,y^1`$ with the given respective data and the same $`R`$, without controls. Put $`Y=y^0-y^1`$ and $`q^{\rm app}=y^1+\chi Y`$. The residual beyond $`R`$ is

```math
dY + E + [A,\chi]Y,\qquad
E_\pm=((a_\pm-V)\cdot\nabla\chi)Y_\pm,\qquad
\|E\|_{X_k}\le C\delta M .
```

Let $`f_1`$ and $`l`$ be the half-sum and half-difference of $`dY`$. Use $`g_1=\eta P l`$ with smooth $`\eta`$ equal to one around the spatial support of $`d`$, supported in a slightly larger strip. It has zero trace. This realizes $`\mathcal C(f_1,g_1)`$ and leaves, in addition to $`E`$, the error

```math
S=[A,\chi]Y+(l-\Delta g_1,-l+\Delta g_1),\qquad
\|S\|_{X_{k+1}}\le C M .
```

Here are the two gains of regularity including at the walls.

```math
l-\Delta g_1=-2\nabla\eta\cdot\nabla P l-(\Delta\eta)P l,\qquad
[P,\chi]p=-P(2\nabla\chi\cdot\nabla Pp+(\Delta\chi)Pp).
```

The latter identity uses the common homogeneous Dirichlet trace. It maps order $`k`$ to order $`k+3`$. Commuting the two derivatives in $`\nabla K`$ through multiplication by $`\chi`$ also gives terms with at most one derivative of $`Pp`$. This proves the estimate for $`[A,\chi]`$. No derivative of the rough transports is commuted with $`P`$.

**Correction on the reference flow.** For every $`D\in X_{k+1}`$ solve

```math
L_0 z=D+\mathcal C(f_2,g_2),\qquad z(0)=z(1)=0
```

with $`\|z\|_{X_{k+1}}+\|f_2\|_{X_{k+1}}+\|g_2\|_{X_{k+3}}\le C\|D\|_{X_{k+1}}`$. To see this take half-sum and half-difference $`D_w,D_j`$, and write $`z_\pm=W\pm\Delta p`$ with $`p`$ zero on both walls. For $`D_V=\partial_t+V\cdot\nabla`$ the equations reduce exactly to

```math
D_V W=D_w+f_2,\qquad D_V p=P D_j+g_2 .
```

Indeed the magnetic operator is the curl of $`\partial_t J\nabla p+[V,J\nabla p]=J\nabla D_V p`$, using the vector-field bracket and incompressibility. Also $`D_Vp`$ has zero trace. Solve these scalar equations without controls forward from zero and backward from zero. Blend the two $`W`$'s and the two **potentials** with $`\chi`$ exactly as above. Take $`f_2`$ and $`g_2`$ to be $`d`$ times the respective forward-minus-backward differences. The potential solutions have order $`k+3`$ since $`V`$ is smooth. This proves the stated bound.

Use this correction with $`D=-S`$. The combined approximate solution $`q^{\rm app}+z`$ and combined controls have the required bounds and endpoints. The only remaining defect is

```math
E+((a_\pm-V)\cdot\nabla z_\pm)_\pm,
```

bounded by $`C_*\delta M`$ in $`X_k`$. In particular the derivative now falls on a correction of order $`k+1`$. Choose $`C_*\delta<1/2`$. Repeat with **minus** this defect as source and zero endpoints, and sum. This proves the linear claim by a norm-convergent series. The equations pass to the limit also for time derivatives in the lower spatial order. All controls in the series have the same support constraint.

## Closing the nonlinear equations

For a trial pair $`q^*`$ reconstruct $`z^{\pm,*}`$ with the prescribed $`b,c`$. Apply the linear solver with

```math
a_\pm=z^{\mp,*},\qquad R_\pm=-Q(v^{\mp,*},v^{\pm,*})
```

and the given endpoint curls. If the small endpoint fields have combined $`C^{m,\alpha}`$ norm $`\epsilon`$, on a ball $`\|q^*\|_{X_k}\le M_0\epsilon`$ we have

```math
\delta\le C(1+M_0)\epsilon,\qquad
\|R\|_{X_k}\le C(1+M_0)^2\epsilon^2 .
```

First fix $`M_0`$ large compared with the endpoint estimate, then take $`\epsilon`$ small. The solver maps the ball into itself. Its outputs also have a common Lipschitz bound $`C_0\epsilon`$ in time in $`C^{k-1,\alpha}`$ by the equations, for $`C_0`$ chosen after $`M_0`$.

For precision about the fixed point, restrict the ball by this latter closed inequality and use the ambient norm $`C_t C^{k,\beta}_x`$ for fixed $`0<\beta<\alpha`$. This is a nonempty compact convex set by spatial compactness, interpolation and Arzelà–Ascoli. The bounds pass to limits by pointwise seminorm inequalities. The displayed solver is continuous there. In detail, the trial fields give convergence of the transports in $`C_t C^{k+1,\beta}`$ and of the sources in $`C_t C^{k,\beta}`$. Their flows converge uniformly with derivatives through order $`k`$ by the flow ODEs. For the single-endpoint integral equations each finite Volterra iterate converges through these derivatives, hence in exponent $`\beta`$ by the common $`\alpha`$ bounds and interpolation. The tails are uniform. For the commutator use the displayed Dirichlet identities, giving convergence one order higher in exponent $`\beta`$. The scalar reference-flow correction therefore converges at this higher order as well. This proves continuity of one defect step including its output defect at order $`k`$. Each fixed finite number of steps is continuous, and the geometric tail is uniform. Schauder's fixed point theorem gives a solution. This argument does not require a differentiable endpoint map in the top norm.

## Restoring the vector equations

The induction residual $`\partial_t B+[u,B]-J\nabla g`$ has zero curl by construction. It is $`J\nabla`$ of

```math
\partial_t Pj+u\cdot\nabla(bH+Pj)-g .
```

This scalar vanishes on **both** walls by tangency and constancy of $`b`$. Thus it is a zero-trace harmonic function and vanishes. The momentum residual $`\partial_tu+u\cdot\nabla u-B\cdot\nabla B`$ has curl $`f`$. Subtract the strip force realizing $`f`$, then subtract a multiple of the closed strip form to cancel the remaining inner period. What remains is a global gradient, giving the pressure with the required sign. Both forces are supported in the actuator.

In particular $`\partial_t q`$ is bounded at spatial order $`k-1`$, so the time derivatives of the reconstructed fields are bounded at order $`k`$. This gives states in $`L^\infty_t C^{m,\alpha}\cap C_t C^{m-1,\alpha}`$ and forces in $`L^\infty_t C^{m-1,\alpha}`$. With the mean fixed the pressure is bounded at order $`m`$ and continuous at order $`m-1`$ by the equations, the lower-exponent continuity in the construction and interpolation.

## Any positive time

The intermediate state $`(0,b_{\rm orig} h)`$ with the original magnetic coefficient is steady without controls since the magnetic convective acceleration is a gradient. Use the small-endpoint construction twice, from the initial state to this intermediate state and from it to the target, multiplying all endpoint fields in each instance by a common sufficiently small $`\tau>0`$ with $`2\tau<T`$. In each leg evaluate at $`t/\tau`$ and divide fields by $`\tau`$, forces and pressure by $`\tau^2`$. This gives the original endpoint sizes and a duration $`\tau`$ per leg. Wait at the steady state for the balance. The joins can use continuous pressure: the constructed curl controls and magnetic control vanish near the endpoint times, $`c`$ and $`\lambda`$ are flat there, and at the steady endpoint the curl equations give zero curl derivatives, hence zero field derivatives. The period adjustment then vanishes there too.

This proves exact steering for the common nonzero projection asked about, with no smallness condition on its original value.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
