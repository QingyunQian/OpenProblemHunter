# PC-3127 · Two singular values of the Biot–Savart potential gradient at high velocity records

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Endpoint regularity under uniformly bounded Biot–Savart vector potential for forced 3D Navier–Stokes](https://openrsi.foundation/openrsi-physics/commons/p/PC-003127/)

**Partial result**

At a breakdown with bounded potential, on each fixed ball in the natural velocity-record scaling, the second singular value of the potential gradient must be comparable from below to the record speed outside an arbitrarily small volume fraction. The same statement excludes potential concentration near any curve of bounded length. Both apply on every single time slice at bounded backward rescaled lag.

Constants are nonconstructive and can depend on the volume fraction, scaled ball, lag range and potential bound. The argument allows the center, time and curve to vary along the sequence. It does not infer a rank defect from boundedness alone.

## A single-time necessary condition for breakdown

Use the data and force of the question. Write $\sigma_2$ for the second largest singular value of a $3\times3$ matrix. Assume
$$
 \sup_{t<T^*}\|L(t)\|_\infty\le B\nu,\qquad B<\infty .
$$
Suppose strong continuation fails. Take velocity records
$$
 M_j=\sup_{0\le t\le t_j}\|v(t)\|_\infty\to\infty,\qquad
 |v(x_j,t_j)|\ge M_j/2 .
$$
Such times exist by the bounded-velocity continuation criterion. In fact, bounded velocity controls the $H^1$ estimate by testing against $-\Delta v$ and bounding the nonlinear pairing by $\|v\|_\infty\|\nabla v\|_2\|\Delta v\|_2$. The force is bounded in $L^2$ and the usual local strong $H^1$ existence theorem then gives continuation with persistence of smoothness.

Fix $R>0$, $D<\infty$ nonnegative, a volume fraction $0<\delta<1$, and $K<\infty$ nonnegative. Define
$$
 Q_j=B(x_j,R\nu/M_j),\qquad
 \tau_j=t_j+s_j\nu/M_j^2,\quad -D\le s_j\le0.
$$
For some $c>0$ and all sufficiently large $j$, **both** inequalities hold uniformly in the choice of lag and of any rectifiable curve $\Gamma$ of length at most $K\nu$ in potential space,
$$
 \frac{|\{x\in Q_j:\sigma_2(\nabla L(x,\tau_j))\le cM_j\}|}{|Q_j|}<\delta ,
 \qquad
 \frac{|\{x\in Q_j:\operatorname{dist}(L(x,\tau_j),\Gamma)\le c\nu\}|}{|Q_j|}<\delta . \tag{1}
$$
A curve here is the image of a continuous rectifiable path. Either violation along arbitrarily high records with $c\to0$ thus gives a continuation test. The bound on the potential can be arbitrarily large.

### 1. Rigidity of a solenoidal analytic map

Let $A:\mathbb R^3\to\mathbb R^3$ be real analytic, divergence free, and $\operatorname{rank}DA\le1$ everywhere. Then $A$ is invariant under translations in a fixed nonzero direction.

It suffices to consider a point of rank one. In a neighborhood where a component $f$ of $A$ has nonzero differential, use it as a coordinate. Rank one says the other components are constant along local level sheets, hence $A=\gamma(f)$ with $\gamma$ analytic and one component of $\gamma(a)$ equal to $a$. Solenoidality says
$$
 \gamma'(f)\cdot\nabla f=0 .
$$
The integral curves of this vector field are locally straight because $f$ is constant along them. Thus for all $x$ in the coordinate neighborhood
$$
 A(x+t\gamma'(f(x)))=A(x)
$$
first for small $t$, then for every real $t$ by analyticity on the whole line. Differentiate with respect to the initial $x$ in the direction $w=\gamma''(f(x))$, keeping $t$ fixed. The left side becomes
$$
 DA(x+t\gamma'(f(x)))w\,(1+t\,\nabla f(x)\cdot w)
$$
and the right side is $\gamma'(f(x))(\nabla f(x)\cdot w)$. If the scalar product were nonzero, choosing its negative reciprocal for $t$ gives a contradiction.

If $\gamma''$ vanishes identically on this interval of parameters then $\gamma'$ is a fixed nonzero direction annihilating $DA$ locally and hence globally. Otherwise shrink to a neighborhood where $\gamma''\ne0$. The two vectors $\gamma',\gamma''$ are independent since the distinguished component has derivatives one and zero respectively. Both are tangent to every level sheet and are constant along each sheet. Thus each local level sheet is open in an affine plane, as seen by taking the scalar product with its constant normal. Analyticity extends the constant value of $A$ to the entire plane. Distinct parameters give distinct values. Their full planes cannot intersect, so they are parallel. Any one fixed direction parallel to the planes annihilates $DA$ locally and then everywhere. This proves the assertion.

### 2. Compactness at the records

Use the variables $x=x_j+(\nu/M_j)y$, $t=t_j+(\nu/M_j^2)s$ and the fields
$$
 u_j(y,s)=v(x,t)/M_j,\qquad A_j(y,s)=L(x,t)/\nu .
$$
Then $\operatorname{curl}A_j=u_j$, $\operatorname{div}A_j=0$, $\nabla_y A_j=M_j^{-1}\nabla_x L$. The viscosity is one, $|u_j|\le1$, $|A_j|\le B$ on intervals exhausting $(-\infty,0]$, and $|u_j(0,0)|\ge1/2$. The projected force equals $\nu M_j^{-3}(\mathbb P f)(x,t)$ with $\mathbb P$ the whole-space Leray projection. This and all fixed derivatives tend uniformly to zero by smooth compact support and the bounded Fourier multiplier of $\mathbb P$.

After subselection $u_j$ tends locally uniformly, including the final slice, to a bounded ancient **mild** solution $u$ of the unforced equations with $|u(0,0)|\ge1/2$. Here are compactness details for the forcing and the endpoint. Use the projected heat formula on each fixed past slab starting one time unit earlier. The convolution kernel $H(t)$ of $e^{t\Delta}\mathbb P\operatorname{div}$ has
$$
 \|H(t)\|_1\le C t^{-1/2},\qquad
 \|\nabla H(t)\|_1\le Ct^{-1}.
$$
They follow by writing the projected heat kernel as the heat kernel times the identity plus the Hessian of its integral from $t$ to infinity and using Gaussian derivative bounds. Its translation difference is bounded in $L^1$ by $C|h|^\alpha t^{-(1+\alpha)/2}$ for $0<\alpha<1$ by interpolation. This gives uniform spatial Hölder control on the smaller slab by the integrable singularity, together with the initial heat term and smooth projected forcing. Restarting the heat formula for a time increment $a$ gives a uniform time modulus $C(a^{\alpha/2}+\sqrt a+a)$ there. Compactness follows on closed slabs. Pass to the limit from any fixed earlier time in the formula by bounded convergence against the heat and integrable Oseen kernels. This is the bounded mild compactness argument of Koch, Nadirashvili, Seregin and Šverák with a vanishing forcing term.

Take $s_j\to s_*$ along a further subsequence. At these times $A_j$ has uniform local $C^{1,\alpha}$ bounds on each ball by interior elliptic estimates for
$$
 -\Delta A_j=\operatorname{curl}u_j
$$
with Hölder data in divergence form and the uniform bound on $A_j$. Thus $A_j(\cdot,s_j)\to A$ locally in $C^1$ on a subsequence. This single field satisfies $|A|\le B$, $\operatorname{div}A=0$, $\operatorname{curl}A=u(\cdot,s_*)$.

### 3. Analyticity and exclusion of translation symmetry

The unforced bounded mild solution extends a short time beyond zero by the $L^\infty$ heat-formula contraction using $\|H(t)\|_1\le Ct^{-1/2}$. The same estimate gives uniqueness on bounded slabs by subdivision. Time analyticity on this enlarged open interval follows from Dong and Zhang, Theorem 3.1, applied to translated and rescaled subintervals.

For clarity, spatial analyticity also follows from a short contraction argument. Restart at a time $a<s_*$ sufficiently close to $s_*$. Add a constant drift $b\cdot\nabla w$ to the right side of the projected equation. In the mild formula its linear term is convolution with $b\cdot\nabla e^{t\Delta}$. For complex $|b|<1$ both this operator and the bilinear term have bounds $C\sqrt{s_*-a}$ in the space-time supremum norm, with the respective input norms factored out. The Picard iterates from the heat term converge uniformly on this ball of parameters for sufficiently small $s_*-a$. They are holomorphic in $b$, also at each fixed point of the final slice. For real $b$ uniqueness identifies the solution with $u(y+(t-a)b,t)$ by translation of the equation. This proves spatial real analyticity of $u(\cdot,s_*)$. By analytic elliptic regularity for the Laplacian, $-\Delta A=\operatorname{curl}u(\cdot,s_*)$ gives real analyticity of $A$.

If $A$ had rank at most one throughout space, Section 1 would give a fixed translation symmetry of $u(\cdot,s_*)$. Forward uniqueness propagates this symmetry for a nonempty time interval even if $s_*=0$. Analyticity in time at each spatial point then extends it throughout the past.

After rotation write $u=(U,w)$ independent of the third coordinate. The first two components form a bounded ancient planar solution. Indeed the horizontal velocity is planar divergence free, and its nonlinear transport uses only the two horizontal derivatives. Testing the three-dimensional weak equation by a planar solenoidal test multiplied by a compactly supported function of the third coordinate of integral one gives the planar weak equation. By Theorem 5.1 of Koch, Nadirashvili, Seregin and Šverák, $U$ is spatially constant. The tensor divergence now has just the vertical component $U\cdot\nabla w$, which is divergence free and is unchanged under the projected heat convolution. For the latter statement the Hessian correction in the kernel representation above vanishes by integration by parts, since the double divergence is zero.

Consequently $w$ solves the heat equation with drift $U(s)$ and no source. Removing the drift by translation gives a bounded ancient caloric function. Its gradient vanishes by the heat kernel gradient estimate from an arbitrarily distant past time. Hence $u$ is spatially constant, and the mild formula makes it constant in time. A spatial constant that is the curl of a bounded potential at $s_*$ is zero. Test against a unit-mass bump of radius $r$ and integrate by parts to bound its size by $CB/r$, then let $r\to\infty$. This contradicts $|u(0,0)|\ge1/2$.

### 4. Uniformity over exceptional sets and curves

At least one two-by-two minor of $DA$ is therefore a nonzero real analytic function, whose zero set is Lebesgue null. Thus $\sigma_2(DA)>0$ almost everywhere. A failure of the first bound along $c_j\downarrow0$ on fractions at least $\delta$ would contradict the local $C^1$ convergence and dominated convergence on $B_R$.

For the second bound scale each curve by $1/\nu$. If its shrinking neighborhood is visited, it meets a fixed bounded ball and has length at most $K$. Parameterize on $[0,1]$ with Lipschitz constant at most $K$. By compactness a subsequence converges uniformly to a Lipschitz path. Failure on a fraction $\delta$ implies $A$ maps a positive-volume set into its image, by local uniform convergence and the closedness of the limit image. This is impossible. Wherever a minor does not vanish, the corresponding two components of $A$ together with the unused input coordinate form local diffeomorphism coordinates. The planar projection of a Lipschitz path has planar measure zero, so its inverse image in this chart is null by Fubini and change of variables. Countably many charts cover the rank-at-least-two locus. The remaining locus is already null. This proves (1).

The proof enforces variation of the potential in at least two independent directions at every fixed finite lag in the record scaling. Boundedness of the potential alone gives no contradiction to this requirement here.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003127/)

[PC-003127, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/156.json) · [Bouzekri, Corollary 2](https://arxiv.org/pdf/2611.31565) · [Koch, Nadirashvili, Seregin and Šverák, Lemma 4.1 and Theorem 5.1](https://arxiv.org/pdf/0709.3599) · [Dong and Zhang, Theorem 3.1](https://arxiv.org/pdf/1907.01687)

## Prior work on this problem

Bouzekri gives a small BMO condition. The ancient-flow compactness and planar Liouville framework of Koch, Nadirashvili, Seregin and Šverák and the time analyticity theorem of Dong and Zhang are used here. The extra step is rigidity of analytic divergence-free rank-one potentials, yielding a local single-slice obstruction. No matching submission was found.
