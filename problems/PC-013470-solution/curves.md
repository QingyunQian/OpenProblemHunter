# Periodic components and invariant curves

Here is a strengthening of the [line theorem](proof.md). It both identifies the periodic components and allows arbitrary ambient dimension. For the original question take $`C=L`$ and $`s=1`$.

Let $`X`$ be a compact complex manifold, $`F:X\to X`$ an open holomorphic map, and $`C`$ an invariant smooth compact connected complex curve. Suppose $`f=F|_C`$ has degree at least two and for some $`s\ge1`$ the map on normal spaces induced by $`DF^s`$ along $`C`$ is identically zero. Put

```math
\mathcal B=\{x:\operatorname{dist}(F^n x,C)\to0\}.
```


**Theorem.**

1. The Fatou set of $`F`$ cuts out exactly the Fatou set of $`f`$ on $`C`$. Every ambient Fatou component meeting $`\mathcal B`$ lies in $`\mathcal B`$ and eventually maps into a periodic component meeting $`C`$.
2. Sending a periodic Fatou component on $`C`$ to its containing ambient component is a bijection onto the periodic components in $`\mathcal B`$. It commutes with dynamics and preserves least periods. For a rotation domain on $`C`$ there is a holomorphic retraction of the containing periodic component onto that domain.
3. If $`C`$ is elliptic the whole basin $`\mathcal B`$ lies in the Julia set.

The uniqueness assertion in part 2 concerns **periodic** components of the slice. It makes no assertion that the slice has no additional preperiodic pieces.

## 1. Preliminary reductions

Use a smooth Hermitian metric. The normal condition gives $`h(F^s x)\le A_0 h(x)^2`$ near $`C`$, for $`h=\operatorname{dist}(\cdot,C)`$. This follows in finitely many adapted charts by Taylor expansion in the normal variables. Between multiples of $`s`$, $`h(F^i x)\le C_i h(x)`$ for each fixed $`i`$, by compactness. In particular $`\mathcal B`$ is open and is the same for $`F^s`$. Convergence to $`C`$ is locally uniform there by the trapping estimate.

As in Section 1 of the main proof, openness gives forward Fatou invariance and taking a positive iterate preserves the Fatou set. Backward invariance follows by composition. When speaking of the map on components we use the component containing the forward image. If a Fatou component meets $`\mathcal B`$, every convergent subsequence of iterates with times tending to infinity has limit taking an open subset into $`C`$. The limit takes the whole component into $`C`$ by the identity theorem. Normality now gives convergence in distance to $`C`$ locally uniformly on the component.

By Riemann–Hurwitz $`C`$ is rational or elliptic. In the elliptic case $`f`$ lifts on the universal cover to $`z\mapsto az+b`$, $`|a|^2=\deg f>1`$. Indeed the derivative of a lift is doubly periodic and hence constant. Its iterates expand the flat metric and there is no Fatou point on $`C`$. Repelling periodic points are dense, since the solutions of $`(a^n-1)z=-b(1+\cdots+a^{n-1})`$ modulo the lattice form a translated lattice of mesh tending to zero upstairs. In the rational case we use the one-dimensional theorems cited in the main proof.

We first describe neighborhoods of the periodic one-dimensional Fatou components. All return times below may be enlarged to multiples of $`s`$.

* At an attracting cycle take a small attracting neighborhood for the return, which has the attracting multiplier and only zero normal eigenvalues.
* At a parabolic cycle kill the root of unity by a return, take $`C=\{v=0\}`$ in a chart with $`u`$ scalar and $`v`$ vector, and use the sectors of Section 5 of the main proof with $`\|v\|<|u|^{k+2}`$. The proof there only uses $`\|v'\|\le A_1\|v\|^2`$. For a sufficiently small sector of each branch, the return preserves the branch, since $`u'/u`$ is close to one.
* For a rotation domain use a smooth tubular retraction $`\pi`$ onto $`C`$ and a rotation coordinate $`\zeta`$ on the domain. Write $`H`$ for the return and $`\lambda`$ for its rotation multiplier. Over a compactly contained round subdisk or closed subannulus the error in $`\zeta(\pi H x)-\lambda\zeta(\pi x)`$ is $`O(h(x))`$. Start in a tube over a smaller invariant region with a gap from the boundary of the larger one. All errors together are smaller than that gap if the tube is sufficiently thin. The functions $`\lambda^{-j}\zeta(\pi H^j x)`$ converge uniformly there by summability. The normal distance tends uniformly to zero. From every sequence tending to infinity one may extract a subsequence along which $`\lambda^j`$ converges, so the actual holomorphic maps $`H^j`$ converge locally uniformly along that subsequence. This proves normality without an affine chart containing the whole tube. The connected open tube meets its return image on $`C`$.

In each case these neighborhoods belong to periodic Fatou components meeting $`C`$. Each point of the one-dimensional Fatou set eventually enters such a neighborhood by Sullivan's theorem and the classification on the sphere. Backward invariance proves the inclusion in the ambient Fatou set, and restriction gives the reverse inclusion on $`C`$.

## 2. Realizing an orbit with only local projections

Suppose some ambient component meeting $`\mathcal B`$ never enters a periodic component meeting $`C`$. This is the contradiction hypothesis needed in place of wandering in Sections 1–4 of the main proof. We explain the changes needed to apply that argument on $`X`$.

Replace $`F`$ for the shooting argument by $`F^s`$. A component periodic for this iterate is periodic for $`F`$. Write $`G=(F^s)^m`$ and $`R=G|_C`$. Use the constants $`D<B<A<Q=2^m`$ there, now computing $`D`$ from the distinct critical points of $`f^s`$. An empty product gives $`D=1`$. Exclude small neighborhoods of superattracting cycles exactly as there, since their traps belong to periodic components meeting $`C`$. The compact set $`K`$ still satisfies the local degree bound for $`R`$. A ball $`W`$ in a late forward image satisfies (1).

Choose finitely many holomorphic charts $`(u,v)`$ with $`C=\{v=0\}`$, each used on smaller sets with room to recenter the scalar coordinate by translation. On these sets

```math
\|v(p)\|\asymp h(p),\qquad
|u(p)-u(\pi p)|\le C_0 h(p).
\tag{7}
```

One obtains uniform radii and bounds by a finite cover. In chart changes use a smaller radius about a center on $`C`$, contained with a fixed margin in the chart being used. In particular no differentiability in the choice of charts is needed. For a fixed iterate the next scalar coordinate in the chosen target chart is $`P_j(u)+O(h)`$, where $`P_j`$ is the expression of $`R`$ in the two curve charts. Thus the boundary and degree estimates of Section 2 hold verbatim. The homotopy contracts an initial graph of vector values by multiplication by a scalar. Its parameter and final equation are still one complex variable, so the entire properness and counting proof applies.

There are two uses of projection to check.

1. For Section 3 measure diameters using $`\pi`$ and take centers $`\pi G^{n_0+j}p`$. Their one-step discrepancies are $`O(h(G^{n_0+j}p))`$ by smoothness and invariance of $`C`$. The constant graph through $`G^{n_0}p`$ can be centered horizontally at $`u(G^{n_0}p)`$, which differs from zero by $`O(\exp(-Q^{n_0}))`$. More precisely take the full constant graph over the initial itinerary disk centered at zero, and inside it a fixed subdisk of radius $`\beta`$ centered at $`u(G^{n_0}p)`$ contained in the open image. Estimate (5) uses the circle of radius $`\beta/2`$ about this new center. The logarithmic mean lower bound is unchanged. If the asserted diameter lower bound fails eventually, (7) adds at most $`O(\exp(-Q^{n_0+j}))`$ to each coordinate bound, still dominated by the radii in that proof. The same contradiction follows.
2. Shrink $`W`$ at the outset by equicontinuity so that at each time $`n`$ its image lies in a single one of the adapted charts, with a uniform margin. At the infinitely many large-diameter times the actual holomorphic coordinate $`u\circ G^n`$ has diameter at least $`c\exp(-A^n)`$ on the smaller ball, by (7) and $`Q>A`$. Apply the derivative and inverse disk argument to that coordinate. It gives a graph with vector normal coordinate over a disk of the asserted size. Choose the desired point $`y`$ on $`C`$ in the middle half of this coordinate disk, and recenter by translation in this same chart. The remaining exact centers $`R^j y`$ can use any of the uniform charts above. Shooting as in Section 4 either enters an attracting trap or gives (6), measured now in the ambient metric.

If the middle half meets the Julia set on $`C`$, shoot to a repelling periodic orbit. For a return multiple of $`s`$ the tangent eigenvalue has modulus greater than one and the normal block is zero. The expanding cone contradiction from Section 5 applies also with vector normal coordinate. This includes the entire elliptic case. Otherwise the lifted point enters one of the neighborhoods in Section 1 above. For a parabolic orbit the faster than exponential error in (6) is smaller than every power of the tangential distance to the parabolic point, as used in the main proof. All alternatives contradict the choice of component. This proves parts 1 and 3.

## 3. Uniqueness of the periodic slice component

A periodic component $`U`$ on $`C`$ lies in a periodic ambient component $`\Omega`$ because an iterate returns points to $`U`$. Conversely let $`\Omega\subset\mathcal B`$ be periodic. It eventually reaches a periodic component meeting $`C`$, so it meets $`C`$ itself, by invariance of $`C`$ and periodicity. The forward images of any point of this intersection eventually lie in periodic curve components. By taking a sufficiently late return to $`\Omega`$, we get a periodic curve component contained in $`\Omega`$.

Suppose two periodic curve components $`U,V`$ lie in $`\Omega`$. Choose a common return $`H=F^p`$ fixing all three components, with $`s\mid p`$ and taking care of phases and roots of unity in any attracting or parabolic cycles.

**Rotation.** If $`U`$ is a rotation domain, choose $`j_i\to\infty`$ with $`H^{j_i}|_U`$ tending to the identity. By normality pass to a subsequence giving $`h_0:\Omega\to C`$. This map is the identity on $`U`$ and is open because it is a nonconstant holomorphic map to a curve. Its image lies in the one-dimensional Fatou set. In fact the maps $`f^m\circ h_0`$ are equicontinuous at every point of $`\Omega`$, since each is a limit of $`F^{m+pj_i}`$ and the equicontinuity bound there is independent of $`m`$. Openness then gives equicontinuity of all $`f^m`$ on the image, by lifting nearby points into arbitrarily small neighborhoods. Connectedness yields $`h_0(\Omega)=U`$, proving the retraction assertion. For $`x\in V`$ we have $`h_0(x)\in\overline V\cap U`$, forcing $`V=U`$.

**Attraction.** If $`U`$ is attracting, $`H^j`$ converges locally uniformly on $`\Omega`$ to its attracting point. Indeed it converges on an ambient open patch about that point and every subsequential limit is constant by the identity theorem. A point of $`V`$ eventually enters a small curve disk in $`U`$ and also stays in $`V`$. Thus $`V=U`$.

**Parabolic attraction.** In this case the same normality and identity argument on an open sector gives $`H^j\to P`$ locally uniformly on $`\Omega`$ for the parabolic point $`P`$. We show that every point in $`\Omega`$ eventually enters one of the same finitely many invariant sectors, and hence that the eventual sector is constant on $`\Omega`$.

Choose coordinates at $`P`$ with $`C=\{v=0\}`$ and $`DH(P)=\operatorname{diag}(1,0,\ldots,0)`$. This is possible by a linear shear preserving $`C`$ since the normal block vanishes. The estimates become

```math
u'=u+a u^{k+1}+O(u^{k+2})+O(\|v\|),\qquad
\|v'\|\le A_1\|v\|^2,\qquad a\ne0,\ k\ge1.
```

Once a late orbit satisfies $`\|v_j\|<|u_j|^{k+2}`$, that inequality persists by $`u_{j+1}/u_j=1+O(u_j^k)`$. The coordinate $`Z=-1/(ka u^k)`$ then satisfies $`Z'=Z+1+O(|u|)`$, so that orbit enters a sector $`\operatorname{Re}Z>M_0`$ with the normal inequality.

If some orbit never satisfies the strict inequality from a sufficiently late time on, then $`|u_j|\le\|v_j\|^{1/(k+2)}`$ and

```math
\sum_j(|u_j|+\|v_j\|)<\infty
```

on this tail by the quadratic bound. This is impossible. Write $`\epsilon_j=C_1(|u_j|+\|v_j\|)`$ for a bound on the operator norm of the derivative error from the diagonal matrix at $`P`$, using the maximum norm. At late times the cone $`\|\delta v\|\le|\delta u|`$ is preserved, and the horizontal component of a vector in it loses at most a factor $`1-\epsilon_j`$ in the sense that $`|\delta u'|\ge (1-\epsilon_j)|\delta u|`$. The product of these lower bounds is positive. Starting at the late orbit point with a horizontal unit vector contradicts convergence of the derivatives to zero there by locally uniform holomorphic convergence to $`P`$. The late orbit point belongs to the open set $`\Omega`$.

The sectors are open and disjoint, and $`H`$ preserves each one, as in Section 1. Their eventual entry sets partition $`\Omega`$ into open sets. Exactly one is nonempty by connectedness. Both $`U`$ and $`V`$ therefore meet the same connected sector on $`C`$, implying $`U=V`$.

This proves uniqueness in all cases. The bijection is equivariant under $`F`$ and $`f`$ by containment, so least periods coincide. The elliptic conclusion uses the uniform normal condition on an iterate. The weaker hypothesis of a negative transverse Lyapunov exponent considered by [Taflin](https://arxiv.org/pdf/0811.4532) is outside this argument.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
