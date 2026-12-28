# Exact Morse index and several prescribed vortex segments

Let $`S`$ be a finite nonempty collection of oriented segments satisfying the geometric and nondegeneracy assumptions of PC-10311 **except** that a segment's two endpoints may belong to different boundary components. Require pairwise disjoint **closed** segments. On each boundary component assume

```math
\#\{\text{initial endpoints}\}=\#\{\text{terminal endpoints}\}.
\tag{B}
```

Write $`L`$ for the total length. Let $`m`$ be the sum of the negative indices of the endpoint distance Hessians on the products of the corresponding boundary surfaces.

**Theorem.** For every sufficiently small $`\epsilon`$ we can choose a smooth stationary Neumann solution in the question with real Morse index **exactly $`m`$**, such that the normalized energy measures converge to length on the union, and the interior Jacobian currents converge to the prescribed oriented sum. Condition (B) is necessary for the current conclusion. In particular for a single segment in the question one can prescribe its orientation and attain precisely its geometric index.

There is also an upper estimate on every fixed eigenvalue. Use the real Neumann Hessian

```math
H_\epsilon=-\Delta+\epsilon^{-2}\big((|u|^2-1)I+2u\otimes u\big)
```

on two real components, with no logarithmic normalization of the operator. For each segment take the normal second variation form $`Q`$ of Section 2 of the [main proof](proof.md) with the $`L^2`$ inner product in arclength. In local axes, if the length is $`l`$ and $`z`$ is arclength, this is

```math
\int_0^l |w'|^2\,dz+
 H_1 w(l)\cdot w(l)-H_0 w(0)\cdot w(0)
```

on $`H^1([0,l],\mathbb R^2)`$, where $`H_i`$ denote the boundary graph Hessians as there. Form the orthogonal sum of all these operators **and** one copy of the scalar Neumann Laplacian $`-\Delta`$ of the whole domain. Write $`\Lambda_j`$ for its eigenvalues in increasing order with multiplicity, starting at $`j=1`$. Then for each fixed $`j`$,

```math
\limsup_{\epsilon\to0}\lambda_j(H_\epsilon)\le\Lambda_j .
\tag{E}
```

We make no assertion of full spectral convergence. The global phase direction gives a zero eigenvalue for the solutions here.

For context see [De Philippis–Pigati](https://arxiv.org/abs/2205.12389) for the variational approach to nondegenerate minimal submanifolds and [Marx-Kuo](https://arxiv.org/abs/2307.09733) for the second inner variation and index lower bound. Below we give the free-boundary argument, the selection for the reverse index inequality and the mixed estimates with the phase modes.

## 1. Oriented closure and the isolation argument

Use all the energy and current conventions of the [main proof](proof.md). If $`\chi`$ is smooth and separately constant near the boundary components, $`d\chi`$ is an interior test and

```math
T(u)(d\chi)=\pi^{-1}\int_\Omega d\chi\wedge du^1\wedge du^2=0
```

by exactness and compact support of $`d\chi`$. Passage to the limit with independent constants gives (B). This necessity concerns oriented convergence.

Conversely pair the ends with the beginnings at each component. Extend each straight segment a little in the exterior and join the paired ends through that exterior collar. The finitely many joining arcs can be taken embedded and disjoint with the specified short end pieces, by perturbation relative to the ends in dimension three. Smooth the joins in the exterior. This gives a smooth oriented link, possibly connecting different segments into one loop. Small changes of all endpoints in the negative directions extend to small smooth deformations of the link, using disjoint neighborhoods for the straight pieces as in the main proof. The compact parts away from the crossings stay exterior. Sum the angular vector fields over the loops and use the distance to the link for the modulus. In each tube, the other parts contribute only a bounded smooth field. This gives exactly (6) of the main proof with the sum of lengths, with the direct sum of the projections $`P`$, and with a ball of dimension $`m`$. The sum of endpoint distances drops by at least $`c|w|^2`$ in these directions.

Both isolation statements of Section 2 there hold for this sum. We spell out the modifications because the individual lengths need not be bounded by their own limiting lengths. Denote the segments by $`S_a`$, lengths by $`l_a`$. In a contradiction sequence all mass measures converge to length on the union. Test once near each midpoint in the arc decomposition of Section 2.1. Tiny loops have vanishing total contribution and an open arc meeting the test has length bounded below. Each selected component of length bounded below has, on a subsequence, a uniform limit in the union by the mass bound. By connectedness and the positive separation, a component meeting a sufficiently small midpoint test is then confined to the neighborhood of its own segment. The orientation estimate there holds with the corresponding axial unit vector. Indeed one may test against a single smooth vector field of norm at most one equal to each of these constants on disjoint neighborhoods. Its integral tends to $`L`$. Thus the selected components are distinct and converge strongly in $`H^1`$ in constant-speed parametrization to the respective full segments, with lengths $`\ell_{ia}\to l_a`$.

For the scale use

```math
s_i^2=h_i+\sum_a\big(|y_{ia}(0)|^2+|y_{ia}(1)|^2\big),
```

where $`h_i<d_i^4`$ is the inner cutting distance and $`d_i`$ the current distance. Each $`\ell_{ia}\ge l_a-O(s_i^2)`$ by axial displacement, and $`\sum_a\ell_{ia}\le L`$. Consequently each $`\ell_{ia}=l_a+O(s_i^2)`$, and all remaining mass, including the excess energy in the stress argument, is $`O(s_i^2)`$. The axial speeds satisfy $`z_{ia}'\le\ell_{ia}`$ with $`\int(\ell_{ia}-z_{ia}')=O(s_i^2)`$. These estimates give $`d_i=O(s_i)`$, $`h_i=o(s_i^2)`$ and the same scaled compactness as (4) there with the sum of squared endpoint norms one. In the length inequality use

```math
\ell_{ia}-l_a\ge
 \frac{\int_0^1 |y_{ia}'|^2\,dt+(z_{ia}(1)-z_{ia}(0))^2-l_a^2}{\ell_{ia}+l_a}.
```

Sum before taking the limit. This gives $`\sum_a Q_a(v_a,v_a)\le0`$ for the scaled displacements in unit-interval coordinates. The direct sum projection yields the first contradiction as before. For the second, test the stress with tangent fields supported near one segment at a time. Formula (2) of the main proof permits subtraction of all main arcs together, at cost $`O(s_i^2)`$. The calculation of (5) then forces $`Q_a(v_a,w)=0`$ for each $`a`$ and all $`w`$, again impossible. This proves the required isolation.

## 2. A fixed-core perturbation and stable sets

We need a selection that also gives an index upper bound. We give details for this particular flow. Throughout this section $`\epsilon>0`$ is fixed and all constants may depend on it.

Let $`A=-\Delta_N`$ on $`\mathcal H=L^2(\Omega,\mathbb R^2)`$ with domain $`H^2_N`$. Extend the reaction gradient $`\epsilon^{-2}(|v|^2-1)v`$ smoothly from $`|v|\le2`$ to a radial potential gradient $`G(v)`$ with bounded first and second derivatives and $`G(v)\cdot v\ge\epsilon^{-2}|v|^2`$ outside. For example smoothly flatten the increasing radial coefficient to a positive constant past radius three. Use the forced flow

```math
u_t+Au+G(u)=h.
\tag{10}
```

We may take $`h`$ smooth and arbitrarily small. Solutions starting at modulus at most $`3/2`$ stay at modulus at most two by the maximum principle for $`|u|^2`$, for small enough forcing. Equilibria satisfy this bound too, for example by testing with their radial excess over radius two.

**Finitely many nondegenerate equilibria.** Let $`\Pi`$ project onto sufficiently many low Neumann modes including the kernel, with first discarded eigenvalue strictly larger than the Lipschitz bound of $`G`$. Take $`h`$ in their span. Given $`\Pi u=x`$, the equation for $`y=(I-\Pi)u`$ at equilibrium is

```math
y=-A_{\rm high}^{-1}(I-\Pi)G(x+y).
```

This is a strict contraction in the high $`L^2`$ space, and its fixed point lies in $`H^2_N`$. It depends smoothly on $`x`$ there. Indeed the linearized equation in the high space is invertible from $`H^2_N`$ to $`L^2`$ by the same contraction and elliptic regularity, and the nonlinear map on $`H^2_N`$ is smooth into $`L^2`$ by Sobolev embedding. Take $`h`$ a regular value of the smooth finite-dimensional map $`x\mapsto Ax+\Pi G(x+y(x))`$, using Sard's theorem. This makes every full linearization $`A+DG(u)`$ invertible by elimination. The equilibria have bounded $`x`$ by the modulus bound and hence form a finite set. Their real negative indices are finite.

**Differentiable time maps with dense derivative range.** Write $`S_t`$ for (10) on $`\mathcal H`$. The globally Lipschitz equation has a global mild flow. For $`t>0`$ the map $`S_t`$ is $`C^1`$ with derivative given by the linearized flow. For detail, the heat semigroup maps $`L^2`$ to $`H^1`$ with norm $`O(t^{-1/2})`$ for $`0<t\le1`$ by the spectral theorem. Interpolation with $`H^1\hookrightarrow L^6`$ gives $`L^2`$ to $`L^4`$ norm $`O(t^{-3/8})`$. Duhamel and the $`L^2`$ Lipschitz estimate give this same $`L^4`$ bound for differences and linearized solutions in terms of their initial $`L^2`$ norms. The quadratic Taylor error of $`G`$ is therefore bounded in $`L^2`$ by $`C t^{-3/4}`$ times the squared size of the initial increment. The singularity is integrable. Duhamel and Gronwall prove differentiability, and applying the same product bound to the difference of the coefficients times a linearized solution proves continuity of the derivative. Iteration gives all positive times.

The adjoint of each linearized time map is obtained by solving forward with the transposed time-reversed coefficient, by pairing forward and backward solutions. It is injective. Indeed for $`w_t+Aw=C(t)w`$, $`\|C(t)\|\le K`$, on intervals where $`w\ne0`$ put $`N=\langle Aw,w\rangle/\|w\|^2`$. Then

```math
N'=\frac{-2\|(A-N)w\|^2+2\langle(A-N)w,Cw\rangle}{\|w\|^2}
 \le K^2/2,\qquad
 (\log\|w\|^2)'\ge-2N-2K.
```

The identities hold almost everywhere away from the initial time, with the numerator of $`N`$ interpreted via the form. Indeed $`Aw,w_t`$ are locally square integrable in time up to the terminal time after starting at a positive time of finite form norm. This follows by testing the spectral truncations of the inhomogeneous linear equation with $`Aw`$ and passing to the limit. The corresponding form derivative follows by the same truncation. A nonzero solution thus cannot first vanish at a finite time. This proves dense range of $`DS_t`$ on $`\mathcal H`$, also when its inputs are restricted to the dense space $`H^2_N`$.

**Avoidance by the whole parameter family.** At an equilibrium of negative index $`r`$, the derivative of the time-one map is $`\exp(-(A+DG(u)))`$. It has an expanding space $`U`$ of dimension $`r`$ and a contracting orthogonal complement $`W`$. There is a local $`C^1`$ graph over $`W`$ containing every forward integer orbit that stays sufficiently close, in the sense that its starting point lies on the graph. To see this in centered coordinates, write the map as $`Bz+R(z)`$ with $`B`$ this derivative and $`R(0)=DR(0)=0`$. Solve for small bounded sequences $`z_i`$ with prescribed $`W`$-coordinate $`w`$ at zero using

```math
(z_i)_W=B_W^i w+\sum_{a<i,\ a\ge0} B_W^{i-1-a} R_W(z_a),\qquad
 (z_i)_U=-\sum_{a\ge i} B_U^{i-1-a} R_U(z_a).
```

Both kernels have summable norms. On a small ball the right side is a contraction, and any orbit remaining in that ball satisfies the formulas by forward and backward iteration. For $`C^1`$ dependence of the fixed point on $`w`$, restrict to the space of sequences tending to zero. The substitution by $`R`$ is $`C^1`$ near zero by continuity of its derivative on each sequence's compact range. The contraction preserves that space and has the same unique bounded fixed point. This justifies using the implicit function theorem on this closed subspace. Taking the $`U`$ coordinate at zero gives the graph.

Let $`a(w)`$ be a $`C^1`$ map to $`\mathcal H`$ defined on a neighborhood of the closed $`m`$-ball of parameters, each value also in $`H^1`$ and bounded in modulus. There are arbitrarily small shifts $`v\in H^2_N`$ such that **no** $`S_j(a(w)+v)`$ lies on these local graphs for any equilibrium with $`r>m`$, any parameter in the ball and any integer $`j\ge1`$.

In fact the graph equation is a submersion onto $`\mathbb R^r`$ in a neighborhood of its graph. After composition with the time map its derivative in $`v`$ is still onto by the dense range just proved. Near each incidence, split $`H^2_N`$ into $`r`$ shift coordinates giving this rank and a closed complement. The equation solves for those $`r`$ coordinates as a $`C^1`$ function of the complement and of $`w`$. On each fixed complementary slice the image from $`m`$ variables to $`r`$ has empty interior, since it is a countable union of Lipschitz images of bounded sets of lower dimension and has zero $`r`$-volume. Cover the incidence set by countably many such charts, then by closed smaller pieces inside them, using separability and the compact closed parameter ball. One may intersect each local zero set with closed balls whose closures are inside the chart. Each piece projects to a closed subset of the shift space by compactness of the parameter ball, with empty interior by the slice argument. Baire's theorem, also over the countably many times, proves the assertion. This argument includes $`m=0`$.

## 3. Choosing index at most $`m`$

At each fixed small $`\epsilon`$ take arbitrarily small smooth forces as above with $`\|h\|_\infty\le\epsilon`$. Approximate the continuous initial family of Section 1 uniformly in $`H^1`$ by a smooth parameter family of convex combinations of finitely many of its members, using a parameter partition of unity. Thus the modulus bound one is preserved. Add a shift as above, small enough to start with modulus at most $`3/2`$ by Sobolev embedding. We can require the changes in normalized energy, $`P`$ and $`d`$ at the initial time each to be at most $`\epsilon`$ uniformly on the ball by compactness and continuity for fixed $`\epsilon`$.

The degree argument of Sections 4–5 of the main proof applies to this family with (10). In detail use the decreasing energy

```math
E_\epsilon(u)-b_\epsilon^{-1}\int_\Omega h\cdot u,\qquad b_\epsilon=\pi|\log\epsilon|.
```

The change from the original energy is uniformly $`o(1)`$ and the dissipation identity is exact for the perturbed energy. The initial degree and the two exclusions on the boundary of the moving parameter set hold for all sufficiently small $`\epsilon`$, uniformly for these choices, by the same compactness contradiction with the first isolation statement. The terminal selections thus have energy $`L-o(1)`$ or greater. Consequently the whole dissipation divided by $`b_\epsilon`$ tends to zero, uniformly over the selected trajectories, regardless of terminal time. The four-dimensional comparison in the main proof uses only these energy bounds and hence holds without change. At a preceding low-speed slice near any first exit the original elliptic residual is $`h-u_t`$, still $`o(\sqrt{b_\epsilon})`$ in $`L^2`$. The second isolation statement excludes that exit. Thus there is a number $`\rho_\epsilon\to0`$ such that on every selected trajectory up to terminal time

```math
d(T(u(t)),S)+|E_\epsilon(u(t))-L|\le\rho_\epsilon .
\tag{11}
```

Uniformity here follows by applying the contradiction argument to any sequence of admissible choices as $`\epsilon\to0`$.

Keep the perturbation and shifted family fixed and take terminal times going to infinity. A subsequence of initial parameters converges in the closed ball, giving by finite-time continuity a **single** forward trajectory satisfying (11) for all times. This trajectory converges to an equilibrium. In fact it is bounded in $`H^1`$ and hence relatively compact in $`L^2`$. Every $`L^2`$ limit along times tending to infinity is stationary by finite total dissipation and continuity, since for fixed $`s>0`$ the $`L^2`$ displacement between $`t`$ and $`t+s`$ tends to zero. The limit set is connected as the intersection of nested compact connected tail closures. Finiteness of the equilibria makes it a singleton. Convergence in $`H^1`$ follows by fixed positive time smoothing of differences, or by the same Duhamel estimate used in Section 2. Its index is at most $`m`$, since convergence to a higher-index equilibrium would place a sufficiently late integer iterate on an excluded graph. The equilibrium inherits (11).

Now send the forces to zero at this fixed $`\epsilon`$, allowing the shifted family to change. The equilibrium equation, modulus bound and Neumann elliptic estimate give a uniform $`H^2`$ bound at this step. A subsequence converges strongly in $`H^1`$ and uniformly to an unforced stationary solution satisfying (11). The index is still at most $`m`$, since any finite-dimensional strictly negative space of the limiting quadratic form remains negative under this convergence. This step allows degeneracy, in particular the phase kernel. As in the main proof, (11) and the Jacobian lower bound give convergence of the measures to the prescribed length measure on the closure. This establishes existence with the index upper bound for every sufficiently small core size.

## 4. The reverse inequality and the spectral estimate

Write $`\nu`$ for the prescribed length measure and $`\tau`$ for the unit tangent. By the stress observation (2) in the main proof the normalized stress converges to $`\tau\otimes\tau\,\nu`$, since all the limiting energy equals the mass of the oriented sum. Consequently

```math
b_\epsilon^{-1}(\partial_i u\cdot\partial_j u)\,dx
 \ \rightharpoonup\ (I-\tau\otimes\tau)\nu,\qquad
 b_\epsilon^{-1}(1-|u|^2)^2\,dx/(4\epsilon^2)\ \rightharpoonup\ 0 .
\tag{12}
```

All convergences here include the boundary. We regard the measure on the left in the first formula as matrix-valued with entries indexed by $`i,j`$.

For a smooth normal field $`w`$ on the segments extend it linearly in $`w`$ to a smooth field $`X`$ on the closure tangent to the boundary, with

```math
X(0,z)=(w(z),0),\qquad \partial_{y_i}X_{\rm hor}(0,z)=0
```

in the axes for each segment. Use $`w(z)`$ horizontally near the axis and $`Df_j(y)w(z)`$ vertically near each endpoint, with cutoffs as in Section 2.2 of the main proof. Take disjoint neighborhoods, and for the finitely many modes needed at a time extend a basis smoothly past the ends and use linear combinations.

Let $`\Phi_t`$ be the flow of $`X`$. Use $`v_X=-b_\epsilon^{-1/2}X\cdot\nabla u`$ as a form test. The $`L^2`$ Gram matrices converge by (12) to those of the normal fields along the segments. The value of the Hessian form at $`v_X`$ is the second derivative at zero of $`E_\epsilon(u\circ\Phi_t^{-1})`$ by stationarity. Change variables before differentiation. By (12) this tends to the second derivative of

```math
\frac12\int_S \det M_t
 \left(|M_t^{-T}e_1|^2+|M_t^{-T}e_2|^2\right)\,d\nu,\qquad
 M_t=D\Phi_t,
```

where $`e_1,e_2`$ are orthonormal normals on each segment. The coefficients and their first two time derivatives are smooth on the compact closure, justifying the differentiated limit. Replacing the half sum by $`|M_t^{-T}e_1\times M_t^{-T}e_2|`$ gives exactly the deformed length. This replacement has zero second derivative error. Indeed the Gram matrix of the two transformed normals is $`I_2+O(t^2)`$ by the prescribed transverse derivatives. Half the trace minus the square root of the determinant is then $`O(t^4)`$ by the two eigenvalues. The length second derivative is the normal form $`Q(w,w)`$ summed over segments, including the endpoint terms. Explicitly, differentiating the speed on an initially unit straight segment gives the integral of $`|w'|^2`$ and the difference of the tangential accelerations of the endpoints. The graph constraints give exactly the displayed $`H_1,H_0`$ terms. Polarization gives the mixed normal entries.

For a smooth real scalar Neumann mode $`\phi`$ use also $`v_\phi=i u\phi`$. The $`L^2`$ products converge to those of the scalars and the form products to their Dirichlet integrals, since $`|u|^2\to1`$ in $`L^2`$ by the energy estimate and $`H_\epsilon(iu)=0`$. In fact the phase form is $`\int |u|^2|\nabla\phi|^2`$. The cross $`L^2`$ products with $`v_X`$ tend to zero since

```math
b_\epsilon^{-1/2}\|\nabla u\|_{L^1}\to0
```

by Cauchy–Schwarz in a thin tube and energy convergence off it. The same argument handles the term $`-iu\Delta\phi`$ of

```math
H_\epsilon(iu\phi)=-iu\Delta\phi-2i\sum_j\partial_j u\,\partial_j\phi .
```

For the other term the mixed form entry is, up to sign, the integral of

```math
b_\epsilon^{-1/2}\sum_{i,j} X_i\partial_j\phi\,
 (\partial_i J_j-\partial_j J_i),\qquad
 J_j=u^1\partial_j u^2-u^2\partial_j u^1 .
```

Integration by parts has no boundary contribution because both $`X`$ and $`\nabla\phi`$ are tangent. The remainder tends to zero by the same $`L^1`$ estimate and bounded modulus. Here only the phase test is in the Neumann operator domain. The normal test need only belong to its form domain.

Use the tests from the first $`j`$ orthonormal eigenfields and eigenfunctions of the stated direct sum. Their Gram matrix tends to the identity and their form matrix to the diagonal of the first $`j`$ eigenvalues. The variational principle proves (E). The normal forms have precisely $`m`$ negative directions by the affine and zero-endpoint splitting in the main proof. This yields the reverse index inequality for small $`\epsilon`$ when $`m>0`$, and the lower bound is automatic when $`m=0`$. Together with Section 3 this proves the theorem.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
