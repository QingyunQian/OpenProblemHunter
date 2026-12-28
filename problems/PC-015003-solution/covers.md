# Finite covers and common angular limits

The [connectedness proof](proof.md) is stable under additional marking and gives estimates for approaches with equal or varying heights. Here $`D=d-1`$ and $`C,H,G,F,X^*,Y^*,S`$ have the meanings in that proof. Write

```math
\Omega=\{a\ne0,\ c_i\ne c_j\ (0\le i<j\le d-2)\},
\qquad c_0=0.
```


**Theorem 1.** Let $`\pi:Z\to\mathbb C^D`$ be a finite surjective algebraic map from a connected normal complex variety, unramified over $`\Omega`$. Then $`\pi^{-1}(S)`$ is connected. Consequently for any connected open neighborhood $`N`$ of $`S`$, the homomorphism

```math
\pi_1(N\cap\Omega)\longrightarrow \pi_1(\Omega)
```

maps onto **each finite quotient** of the target. Here $`\Omega`$ is the ordered configuration space of $`d-2`$ distinct nonzero complex numbers times $`\mathbb C^*`$. In particular every neighborhood of $`S`$ contains a loop on which the parameter $`a`$ winds once around zero and never vanishes.

**Theorem 2.** Use $`Z`$ as above, including the identity cover, and fix an affine embedding. Normalize each lifted torus law to be a probability. For $`v`$ in any compact subset of $`C`$, including ties among its entries, the law at log radii $`tv`$ converges to the normalized lifted bifurcation measure with quadratic Wasserstein distance $`o(\sqrt t)`$ uniformly in $`v`$. There is also a common pointwise angular limit. On each local sheet and for almost every angle with distinct coordinates, the inverse tends to the same point for **all** approaches

```math
x+i\theta'=tv+i(\theta+t\beta),\qquad
v\in K\Subset C,\quad |\beta|\le B<\infty .
\tag{A}
```

The error, maximized over this approach region, is $`o(\sqrt t)`$ pointwise almost everywhere and in local angular $`L^2`$. The inverse here is taken in logarithmic coordinates for $`F\circ\pi`$. Distinctness is imposed on the limiting angles, not on the heights. There is no assertion of a continuous landing map at all angles.

## 1. Covering the positive cone

We have $`X^*\subset\Omega`$. The marks are distinct by distinct critical values, and $`a=0`$ would make the critical point zero fixed, with height zero. The map

```math
\pi_1(X^*)\longrightarrow \pi_1(\Omega)
\tag{B}
```

is onto. In fact a small polydisk about $`c=0`$ times an annulus about a sufficiently large circle $`|a|=R`$ lies in $`X`$, by compactness and the equal positive heights at the unicritical parameters there. Take a base point of $`X^*`$ in this product. Any loop of ordered distinct nonzero points can be moved inside the small polydisk by simultaneous positive radial scaling. For based loops one may take scaling depending continuously on the maximum modulus of the entries and equal to one near the base point. The $`a`$ coordinate retracts radially onto an interior circle through the base point. This realizes any class by a loop in the product intersected with $`\Omega`$. Within this open set perturb the loop relative to the base point to miss the remaining complex diagonals $`F_i=F_j`$. This is possible by real codimension at least two, for example by transversality to a locally finite smooth stratification of the analytic set. This proves (B).

Normality and connectedness imply irreducibility, and removal of a proper analytic subset from a connected normal space leaves it connected. In particular the covering over $`\Omega`$ is connected. By (B) its restriction to $`X^*`$ is still connected, by transitivity of the monodromy. Thus $`F\circ\pi`$ gives a connected finite unbranched cover of $`Y^*`$.

## 2. The measure on the cover

The variety $`Z`$ is affine since $`\pi`$ is finite. Use an embedding in affine space with parameter coordinates included. On $`Z`$ write $`\widetilde H_j=H_j\circ\pi`$, $`\widetilde G=G\circ\pi`$. These are restrictions of continuous plurisubharmonic functions in ambient variables. Form Bedford–Taylor products on the integration current $`[Z]`$. We use them also for the trace in the next section. For continuous potentials the usual continuity under locally uniform approximation here follows inductively by writing $`dd^c u\wedge T=dd^c(uT)`$ for positive closed $`T`$. The previous-stage weak convergence gives locally bounded masses. Smooth local approximations show positivity. Thus no manifold assumption at the singularities of $`Z`$ is needed.

For any $`v\in C`$ consider the top product

```math
\nu_{t,v}=\bigwedge_{j=1}^D dd^c\max(\widetilde H_j,tv_j)\wedge[Z],
 \qquad
 \nu_0=\bigwedge_{j=1}^D dd^c\widetilde H_j\wedge[Z].
\tag{C}
```

We use consecutive labels $`1,\ldots,D`$ for the heights. For strict heights the calculation (2) of the main proof identifies $`\nu_{t,v}`$ with lifted normalized angular Lebesgue measure, each sheet having the same weight. Its total mass $`m`$ is the degree of $`F\circ\pi`$ over $`Y^*`$. For tied heights take a sequence of strict vectors tending to $`v`$. Away from angular collisions all inverse branches continue locally and the sums of the test function over them converge. These sums are bounded by $`m`$ times its sup norm. Angular collisions are Lebesgue null, so dominated convergence and continuity of the products give exactly the same formula, summing only over the regular fibers at almost all angles. All supports for $`t`$ bounded and $`v`$ in a compact set lie in a common compact set by properness. In particular $`\nu_0`$ has mass $`m`$.

The support of $`\nu_0`$ is exactly $`\pi^{-1}(S)`$. Pushing (C) down for strict heights and passing to the limit gives the base measure times $`\deg\pi`$. Over $`\Omega`$, on each sheet, $`\nu_0`$ is the base measure in local coordinates. The base measure gives zero mass to the proper analytic subset complementary to $`\Omega`$ by the Bedford–Taylor noncharging property for locally bounded potentials. A finite surjective map of pure-dimensional complex spaces to a manifold of the same dimension is open. Locally at a fiber this follows by isolating its points over a small ball and using the finite mapping theorem on each piece. Thus every neighborhood of a point over $`S`$ maps onto a neighborhood of its projection and contains, arbitrarily close, lifts of points of $`S\cap\Omega`$. Each of those is in the support on its sheet. This proves both inclusions.

We now apply Sections 3–5 of the main proof with $`F\circ\pi`$, using all the affine coordinate functions of $`Z`$ for the inverse maps. For clarity the energy bound used there follows in Section 3 below. In a chamber with rationally independent speeds, the $`L^2`$ boundary map on each torus component has squared increments $`o(h)`$ along translation by $`hv`$, by the same Cauchy–Schwarz estimate. A separation of the lifted support thus gives labels with $`L^1`$ increments $`o(h)`$, constant on each component by subdivision and ergodicity. On angle boxes off the collisions the labels agree across all chambers by (4) of the main proof, or by Theorem 2 below. They therefore define a locally constant label on the connected covering of Section 1. This proves connectedness of $`\pi^{-1}(S)`$.

For the topological conclusion, realize the regular connected cover associated to any finite quotient of $`\pi_1(\Omega)`$ by a finite étale cover of the smooth affine variety $`\Omega`$ by the [Riemann existence theorem](https://www.math.mcgill.ca/goren/SeminarOnCohomology/Milne.pdf#page=28). Normalize affine space in its function field. Finiteness of normalization for a finite extension of the function field of a complex affine variety gives a map as in the theorem. Every component of $`\pi^{-1}(N)`$ maps onto $`N`$ by properness and openness. All components would therefore meet the connected $`\pi^{-1}(S)`$, so there is only one. Removing the inverse of the excluded analytic locus leaves it connected by normality. The action of the image of $`\pi_1(N\cap\Omega)`$ on the regular fiber is transitive, giving the asserted surjection onto the finite quotient.

Finally $`S`$ is disjoint from $`a=0`$, since there the zero critical point is fixed and superattracting, hence passive in a neighborhood. In any neighborhood take the component containing $`S`$ after excluding $`a=0`$. The winding image of loops in its intersection with $`\Omega`$ is a subgroup of $`\mathbb Z`$ surjecting modulo every positive integer. It is therefore $`\mathbb Z`$. In particular $`a/|a|`$ on $`S`$ has no continuous real argument. Such an argument could be extended to a neighborhood and corrected there by a small continuous branch of the residual argument, contradicting the loop assertion.

## 3. Uniform radial energy up to ties

Set

```math
U_v=\max_j(\widetilde H_j/v_j),\qquad
 T_v=(dd^c U_v)^{D-1}\wedge[Z],\qquad
 \lambda_v=T_v\wedge\omega ,
```

where $`\omega`$ is the chosen ambient Euclidean Kähler form. Denote by $`p(tv+i\theta)`$ any local inverse of the lifted logarithmic map. In an integral over angles sum over sheets, using normalized Haar measure on the angle torus. On angles with pairwise distinct coordinates the inverses continue along each radial ray, also for tied speeds. Write $`D_v p`$ for the real horizontal directional derivative in log coordinates.

By Section 3 of the main proof, for $`v`$ in a compact subset $`K\Subset C`$,

```math
\int_0^r\int\sum_{\rm sheets}|D_v p(tv+i\theta)|^2\,d\theta\,dt
 \ \le\ C_K\,\lambda_v\{0<\widetilde G\le C_K r\}.
\tag{D}
```

Indeed on the regular charts the squared norm is the trace density on the complex lines where all $`\widetilde H_j/v_j`$ agree. The constant involves only the fixed normalization and the determinant of the linear change in the angular variables, bounded above and away from zero for $`v\in K`$. Angular collisions can simply be omitted on the left, and extra trace on the right only helps. This proves the finite energy assertion needed for Theorem 1.

The right side tends to zero uniformly on $`K`$. The possible mass **at zero** must be handled here. For nonnegative continuous plurisubharmonic functions $`u\ge w`$ and a positive closed current $`T`$,

```math
{\bf1}_{\{u=w\}}\,dd^c u\wedge T
 \ \ge\ {\bf1}_{\{u=w\}}\,dd^c w\wedge T .
```

In fact $`\max(u-\delta,w)`$ agrees with $`w`$ in a neighborhood of that equality set and converges uniformly to $`u`$. The positive currents in this approximation dominate the fixed restriction on the right, hence so does the limit. Apply this successively in the factors of $`T_v`$. If $`v_n\to v`$ then $`(1-\epsilon_n)U_v\le U_{v_n}\le(1+\epsilon_n)U_v`$ for $`\epsilon_n\to0`$. The inequalities hold also for the ambient extensions using the parameter coordinates. On $`E=\{\widetilde G=0\}`$ all the potentials are zero, giving

```math
(1-\epsilon_n)^{D-1}\lambda_v|_E
 \ \le\ \lambda_{v_n}|_E
 \ \le\ (1+\epsilon_n)^{D-1}\lambda_v|_E .
\tag{E}
```

On compact regions the measures $`\lambda_{v_n}`$ converge weakly against compactly supported tests by locally uniform convergence of the potentials. If $`r_n\downarrow0`$, bound the mass on $`\{\widetilde G\le C_K r_n\}`$ from above in the limit by $`\lambda_v\{\widetilde G\le b\}`$ for each $`b>0`$ by compactness of the closed sublevel and the closed-set inequality. Let $`b`$ decrease to zero and subtract the masses in (E). This proves the uniform assertion by subsequences.

Cauchy–Schwarz on radial segments gives a limit on almost every ray for each fixed $`v`$. Pair the point at time $`t`$ with its limit using the same angle and lifted ray. The limit has law $`\nu_0/m`$ by (C). The mean squared displacement is bounded by $`t/m`$ times the left hand side of (D) with $`r=t`$, hence is $`o(t)`$ uniformly on $`K`$. This proves the quadratic Wasserstein assertion.

## 4. One null set for all approaches

Take nested angle boxes $`B_0\Subset B_1`$ with the closure of the larger box avoiding all angular coincidences. Choose a single sheet over $`C+i B_1`$, which is possible by simple connectivity. Let $`K\Subset C`$ and $`B<\infty`$ be as in (A). Define

```math
L(t,\theta)=\sup_{v\in K,\ |\beta|\le B}
 \|Dp(tv+i(\theta+t\beta))\|.
```

Here $`Dp`$ is the entire complex derivative. For a sufficiently small $`r_0>0`$,

```math
\int_{B_0}\int_0^{r_0} L(t,\theta)^2\,dt\,d\theta<\infty .
\tag{F}
```


To see why a **radial** bound controls all these derivatives, set $`z_0=tv+i(\theta+t\beta)`$. Choose $`\delta>0`$ small so that $`z_0+tw`$ for $`|w|<\delta`$ stays over a compact set $`K'\Subset C`$ of rescaled real parts and angles in $`B_1`$. Write $`p_j=\partial p/\partial z_j`$. The function

```math
W(w)=\sum_j (v_j+\Re w_j)\,p_j(z_0+tw)
```

is the radial derivative at the new point with speed $`v+\Re w`$. Multiply by $`w_l`$ and integrate over the complex ball in $`w`$. Holomorphic power series and coordinate rotations give

```math
\int_{|w|<\delta} w_l W(w)\,dw
 =\frac12\,p_l(z_0)\int_{|w|<\delta}|w_l|^2\,dw .
```

Only the antiholomorphic linear term of the weight can contribute. One can first take a smaller closed ball to justify termwise integration. Cauchy–Schwarz now gives

```math
L(t,\theta)^2\le C'\int_{K'}\int_{|\gamma|\le B+\delta}
 |D_{v'}p(tv'+i(\theta+t\gamma))|^2\,d\gamma\,dv'.
```

Indeed the translated integration balls for each $`v,\beta`$ fit in this same product domain, with Jacobian one in the rescaled variables. Integrate over $`\theta\in B_0`$, change angles by translation, then integrate in $`t`$. The uniform bound (D) on $`K'`$ proves (F).

Enlarge $`K`$ to its compact convex hull and include a fixed reference speed $`v_0`$ in that hull. For fixed $`\theta`$ satisfying (F), along each path in (A) with constant $`v,\beta`$ the derivative is bounded by $`(|v|+B)L(t,\theta)`$. Each path has finite length up to the boundary and its distance to its limit at time $`t`$ is at most

```math
C\sqrt t\left(\int_0^t L(s,\theta)^2\,ds\right)^{1/2}.
\tag{G}
```

All the limits coincide. Indeed at fixed time the segment to the point of the reference ray has image length at most $`C t L(t,\theta)`$. There is a sequence $`t_i\to0`$ on which this tends to zero, by (F) at the chosen angle. This works simultaneously for every path in the given family. Bound (G) is uniform and has $`L^2(B_0)`$ norm $`o(\sqrt t)`$ by (F). Exhausting speeds, angular offsets and the distinct-angle locus by countably many such choices proves the common limit assertion. The uniform bound for each family also covers varying choices of $`v`$ and $`\beta`$ in (A). This completes the proof.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
