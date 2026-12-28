# Open patches of nonuniformity on parabolic hypersurfaces

In Part II of [the main proof](proof.md) the failure of a flow box was obtained on accumulating curves. One can force a relatively open set in each of the parabolic hypersurfaces used there. The argument also extends to higher degrees.

**Theorem.** For each polynomial degree $`d\ge4`$ there is a connected open set of full polynomial moduli with $`d-3`$ specified critical points escaping, in local marked coordinates, such that $`T_{\rm bif}^2`$ has the following property. For infinitely many distinct prime periods $`q`$, a relatively open nonempty piece of a smooth simple parabolic hypersurface of exact period $`q`$ is in the support, and **no point of that piece admits a uniform flow box**. The pieces can be taken with all critical points simple. They accumulate inside the open set and cannot all be removed by a proper relatively closed analytic subset.

In particular the set of failures has Hausdorff dimension at least $`2d-4`$ in these examples. The openness here is relative to a hypersurface. Its trace measure for the current can still be zero.

## 1. Parameters and a crossing criterion

Use the main proof's notation and replace its quartic model by

```math
f(z)=z^3+e z^d+\sum_{j=4}^{d-1} b_j z^j-3u^2 z+c.
 \tag{15}
```

Write $`b`$ for the $`d-4`$ extra parameters, absent in degree four. This is a full chart near the double critical at zero, with a local choice of marking. Translation locates the inflection point and scaling normalizes the cubic coefficient. The two nearby criticals separate as $`\pm u+O(u^2)`$ and the other criticals are simple at $`b=u=0`$, $`e\ne0`$. A map used below at a double critical has no affine stabilizer. An affine map commuting with it must fix the unique double critical and also its image $`c\ne0`$. Use $`u^2`$ for the unmarked chart.

Take $`b=u=0`$, $`|c|\le3`$. For $`0<|e|`$ sufficiently small all $`d-3`$ outer criticals escape. They satisfy $`z^{d-3}=-3/(de)`$ and their values have size comparable to $`|e|^{-3/(d-3)}`$, beyond an escape radius $`C|e|^{-1/(d-3)}`$. On $`|z|=3`$ we have $`|f(z)|>3`$ uniformly for $`|e|<e_0`$, including $`e=0`$.

Start with the exact-prime-period parabolics of the cubic from Section 7. Their proper continuation over $`|e|<e_0`$ with all orbit points in $`|z|<3`$ works without change. Indeed the boundary inequality prevents a first exit of a path in the immediate basin, so the basin must use the sole inner critical point zero. It also excludes $`|c|=3`$ in a limit, since $`c=f(0)`$. Thus the two analytic equations of Section 7 have proper projection with finite fibers. A component through the cubic covers the disk and retains exact period outside a discrete set on its normalization. The parabolic is simple there by the single available critical orbit.

Here is another check of transverse unfolding that works for all the degrees in (15). At the cubic the derivative in $`c`$ of $`f^q(z_0)-z_0`$ at a parabolic orbit point is nonzero. If it vanished, the sum of the cycle residues of $`Q/f'`$ in the notation of Section 7 would be zero, by the formula for $`\ell(1)`$. The residue at infinity vanishes, and there is just **one** finite critical point. Hence its residue also vanishes. As in that section this implies $`f_*Q=Q`$ as quadratic differentials, since all finite principal parts agree and the coefficients decay at infinity. For degree three the pushforward at infinity first improves $`O(1/z)`$ to $`O(|z|^{-2+1/3})`$, so the invariant rational coefficient is $`O(z^{-2})`$. The coefficient of $`z^{-2}`$ is divided by three, proving integrability. Equality of the norms under pushforward now gives the same impossible pullback order at infinity as in Section 7. This proves the derivative assertion at $`e=0`$ and therefore off a discrete set of the continuation. We use ordinary points there, with $`c=c_*(u,e,b)`$ on the simple parabolic hypersurface $`H`$.

Keep the two repellers of Section 7, an outer fixed point and an inner fixed point, with multipliers $`\lambda,\mu`$. The inner one tends to a repelling fixed point at the cubic. For the outer one $`z^{d-3}\sim-1/e`$ and $`\lambda\sim(3-d)z^2`$ near the cubic, by its fixed point equation. Thus on the continuation with fixed points marked, $`\lambda`$ is nonconstant and

```math
R=\frac{\log|\lambda|}{\log|\mu|}
```

is nonconstant, by continuation back toward the cubic. As there, all periodic orbits other than the parabolic and infinity are repelling, since the finite criticals go to the parabolic or escape. The markings can be continued along the smooth curve avoiding discrete exceptions, on a finite cover if necessary. We may choose a base point $`\eta_*=(0,e_*,0)`$ on $`H`$, with $`e_0/3<|e_*|<2e_0/3`$, where $`\lambda`$ is nonreal and the real differential of $`R`$ in the complex variable $`e`$ is nonzero. Both are dense open conditions there by real analyticity and nonconstancy. Work on a small polydisk of $`\eta=(u,e,b)`$ on $`H`$ about this point. The two inner criticals remain in the parabolic basin, the outer ones in the basin of infinity.

Recall the following consequence of Sections 6, 8 and 9. Write $`A_0(\eta)=a_+-a_-=u^3 a(\eta)`$ for the difference of the two incoming phases, $`a(\eta_*)\ne0`$. Given outgoing marks $`w_1,w_2`$ eventually hitting the outer and inner repellers respectively, suppose

```math
A_0=w_1-w_2
\tag{16}
```

defines a smooth graph in $`u`$ with nonzero equation derivative there and $`u\ne0`$. If $`R`$ has nonzero differential in $`e`$ along the graph with $`b`$ fixed, the parameter admits no uniform flow box. Indeed the simultaneous landings from the parabolic transition force the graph to be a plaque in any such box. Independently moving the marks by long inverse iterates at the two repellers produces distinct forced graphs crossing it arbitrarily close to the given point.

For the higher-dimensional version, the extra coordinates $`b`$ are holomorphic spectators in the transition estimates of Section 11. The two equations in the common phase and $`u`$ have rank two by the nonzero derivative in (16). Their solutions for the nearby actual landings are graphs over $`(e,b)`$, of dimension $`d-3`$, exactly the plaque dimension. The bounded-orbit argument of Section 6 still applies since $`d-3`$ other criticals escape. In the crossing step fix $`b`$ and solve the same one-variable logarithmic equation in $`e`$ as in Section 9. Changes of the marks tend to zero with their first derivatives on smaller parameter neighborhoods, so the altered graphs are still regular in $`u`$. Their distinct tangents already appear on this slice. This proves the criterion in all degrees under consideration.

## 2. A stable difference of two continua

We will use the following elementary planar fact. Suppose $`K_1,K_2`$ are compact connected sets in $`\mathbb C`$, each of empty interior. Let $`x_0,x_1\in K_1`$ and $`y_0,y_1\in K_2`$ have real-linearly independent chords $`V=x_1-x_0`$, $`W=y_1-y_0`$. There is an open disk $`D`$ with closure avoiding zero such that

```math
D\subset g_1(K_1)-g_2(K_2)
\tag{17}
```

for all continuous maps $`g_i`$ sufficiently uniformly close to the respective inclusions. Local connectedness is unnecessary.

To prove it, use polygonal paths $`\alpha_l,\beta_l`$ between the indicated endpoints whose vertices belong to the respective sets and whose mesh in the plane tends to zero. Such chains exist by connectedness. On the unit square the map $`\alpha_l(t)-\beta_l(s)`$ descends modulo $`\mathbb Z V+\mathbb Z W`$ to a map of tori of degree of absolute value one, by linear interpolation to the two chords. Fix a target on the latter torus off the images of

```math
(K_1-y_0)\cup(K_1-y_1)\cup(x_0-K_2)\cup(x_1-K_2)
```

and off the class of zero. This is possible since the sets are compact with empty interior, and only finitely many lattice translates enter any given bounded region.

All its lifts have uniformly positive distance from the four boundary images for large $`l`$. The sum of the planar degrees at the lifts equals the torus degree by additivity on the interior of the square. Only finitely many lifts can contribute, since all the paths are bounded. Passing to a subsequence gives one lift with nonzero degree for all those $`l`$. A fixed small disk about it still has nonzero degree, even if all vertices are moved by sufficiently small amounts, by homotopy invariance on the boundary. Move them by $`g_1,g_2`$ and join the new vertices in the same order. The resulting path differences cover the disk. For each pair of continuous maps the new mesh still tends to zero by uniform continuity. Passing to compact limits gives (17).

## 3. A moving continuum

At the base point write $`D_3=\{|z|<3\}`$ and form the nested pullbacks

```math
U_0=D_3,\qquad U_{l+1}=D_3\cap f^{-1}(U_l).
```

Inside $`D_3`$ the map over $`D_3`$ is proper of degree three, by the boundary estimate and Rouché. The orbit of zero stays inside, so $`c=f(0)\in U_l`$ for all $`l`$. Each $`U_{l+1}`$ is a single disk compactly contained in $`U_l`$. Indeed the component containing zero has degree at least three by its local degree, hence accounts for the whole pullback inside $`D_3`$. Inductively the boundary is smooth since the sole inner critical value is interior, and Riemann–Hurwitz with total inner branching two gives Euler characteristic one. Compact containment follows inductively from properness and the boundary estimate.

The boundary of $`K_0=\bigcap_l\overline U_l`$ is a connected compact subset of the Julia set containing the inner repelling fixed points. In detail, the connected boundaries $`\partial U_l`$ converge in Hausdorff distance to $`\partial K_0`$. Every accumulation point belongs to $`K_0`$ and cannot be interior. Conversely near any point of the latter boundary there are points outside $`K_0`$, hence eventually outside the nested closures, forcing nearby boundary points. The interior of $`K_0`$ is in the Fatou set by boundedness, so the inner repellers are on the boundary. Conversely a Fatou point on the boundary would have a neighborhood staying in $`D_3`$ for all iterates by equicontinuity, as all of $`K_0`$ stays uniformly away from $`\partial D_3`$. This would make it interior.

In any sufficiently small closed disk about the chosen inner fixed point $`p_\mu`$ there is a nontrivial continuum $`K`$ in this boundary containing $`p_\mu`$. For example take polygonal chains in the boundary from the point to another point outside the disk, with mesh tending to zero, stopping at first exit. A Hausdorff limit of the joined chains up to exit is connected and lies in the closed disk and the boundary, meeting both its center and circle. Here a chain in the boundary means its **vertices** are in the boundary. The continuum has empty interior.

We will use holomorphic motions $`h_\eta(x)`$ for $`x`$ in the base Julia set, with $`h_{\eta_*}(x)=x`$. In this setting they follow directly from the two backward orbits. On our parameter polydisk in $`H`$ every preimage of either marked repeller is simple, since all criticals are in Fatou basins. All the finite preimage sets therefore continue holomorphically with their markings on this simply connected polydisk, including all coincidences between different depths. Indeed the roots at smaller depths persist as roots at larger depths for the same fixed point, and the other roots cannot collide with them. Their union at the base is dense in the Julia set, even using either repeller alone.

The motions are locally uniformly bounded by an escape radius. For any sequence of marked points tending to $`x`$ at the base, all convergent subsequences of motions have the same limit. Two candidate limits agree at the base, and differences of distinct marked motions have no zeros. Hurwitz on complex lines through the base forces equality, after pairing terms of the two sequences and treating identical terms separately. Normality thus gives a unique limit. The same argument by approximation gives continuity in $`x`$ for locally uniform convergence in $`\eta`$, hence joint continuity. In particular all parameter derivatives converge on smaller polydisks. This construction uses the persistence of the parabolic basin only **on** $`H`$.

## 4. Two nearby families of outgoing points

Use a linearizing coordinate $`L_\eta`$ centered at the outer repeller $`p_\lambda`$, with $`L_\eta\circ f_\eta=\lambda(\eta)L_\eta`$ locally. The choices are holomorphic on a smaller polydisk. Take an outgoing point $`w_*`$ mapping under $`\Psi`$ to $`p_\lambda`$ at the base. Existence and regularity are as in Section 8. Invert $`L_\eta\circ\Psi_\eta`$ there to get

```math
\chi_\eta(z)=w_*(\eta)+C(\eta)z+O(z^2),\qquad C(\eta_*)\ne0.
```

Choose a preimage of $`p_\mu`$ sufficiently near $`p_\lambda`$ in the linearization neighborhood. This is possible by density, and it is regular. Let $`B_\eta`$ be this local inverse of a fixed iterate followed by $`L_\eta`$, defined on a neighborhood of $`p_\mu`$. Shrink the disk used to choose $`K`$ so that

```math
D_\eta(x)=B_\eta(h_\eta(x))
```

is defined for $`x\in K`$ and for base Julia points in a neighborhood of it. Use smaller parameter neighborhoods throughout. The set $`E=D_{\eta_*}(K)`$ is still a nontrivial continuum of empty interior since $`B_{\eta_*}`$ is univalent there.

For large $`m`$ and $`x,y\in K`$ use the two outgoing points

```math
w_{1,m}(\eta,x)=\chi_\eta\big(\lambda(\eta)^{-m}D_\eta(x)\big),\qquad
w_{2,m}(\eta,y)=\chi_\eta\big(\lambda(\eta)^{-m-1}D_\eta(y)\big).
\tag{18}
```

The small linearizing disk can be chosen so the indicated forward iterates up to depths $`m,m+1`$ stay there. If $`x`$ belongs to the backward orbit of the outer point and $`y`$ to that of the inner one, these are genuine marks of exactly the two types required in (16). For general $`x,y`$ they are locally uniform limits of those marks. The two approximating sequences may be chosen separately.

Write $`\zeta=(e,b)`$ and $`\lambda_0(\zeta)=\lambda(0,\zeta)`$, and choose a local logarithm. Put

```math
u=\lambda_0(\zeta)^{-m/3}v,\qquad \eta=(u,\zeta).
```

For bounded $`v`$, $`m|u|\to0`$ uniformly and $`(\lambda_0/\lambda(\eta))^m\to1`$. Multiply equation (16) by $`\lambda_0^m/C(\eta_*)`$. The left hand side becomes

```math
\frac{a(\eta)}{C(\eta_*)}\,v^3.
\tag{19}
```

The right hand side is the difference of the two functions

```math
\frac{\lambda_0^m}{C(\eta_*)}(w_{i,m}-w_*(\eta)),\qquad i=1,2.
```

They converge respectively to

```math
\frac{C(0,\zeta)}{C(\eta_*)}D_{(0,\zeta)}(x),\qquad
\frac{C(0,\zeta)}{C(\eta_*)}\lambda_0(\zeta)^{-1}D_{(0,\zeta)}(y).
\tag{20}
```

Convergence is uniform in the two labels and locally uniform with all parameter derivatives on smaller polydisks in $`(v,\zeta)`$. In particular the limiting right hand side is independent of $`v`$.

## 5. A full relatively open patch

At $`\zeta_*=(e_*,0)`$ the two limiting sets in (20) are $`E`$ and $`\lambda(\eta_*)^{-1}E`$. Take the same two distinct points in $`E`$ before scaling. The resulting chords are nonparallel by the nonreal multiplier. Apply (17) and choose a nonzero $`v_*`$ for which

```math
a(\eta_*)v_*^3/C(\eta_*)\in D.
```

On a fixed small product of open disks in $`(v,\zeta)`$ about $`(v_*,\zeta_*)`$, for all sufficiently large $`m`$, (19) is in $`D`$. The two maps in the right hand side of the scaled equation are uniformly close to the two inclusions in (17), using the homeomorphism of $`K`$ onto $`E`$ and its scaled copy to identify the labels. Consequently **each** parameter in this product satisfies (16) for some pair $`x,y\in K`$. No continuous selection of the pair is needed.

At each such solution the $`v`$ derivative of the scaled equation is bounded away from zero uniformly, by (19)–(20) and $`v_*\ne0`$. The $`\zeta`$ derivatives are uniformly bounded. Its implicit graphs therefore have bounded first derivatives in $`v=v(\zeta)`$. In the original $`u`$ coordinate their $`e`$ derivatives tend uniformly to zero since differentiating the scale costs only an extra factor $`O(m)`$. Shrinking about $`\zeta_*`$ if necessary, $`R`$ along those graphs has nonzero differential in $`e`$ at fixed $`b`$.

Now fix such a parameter and its pair. Approximate $`x`$ by points of the backward orbit of $`p_\lambda`$ and $`y`$ by points of the backward orbit of $`p_\mu`$ as in Section 4 above. Locally uniform holomorphic convergence and the nonzero derivative give nearby solutions with the **same** $`\zeta`$, still regular, still with nonzero differential of the restricted $`R`$, and still with $`u\ne0`$. The crossing criterion shows that those parameters are support points without a uniform flow box. The same holds at their limit since support is closed and a uniform flow box would also work locally at all nearby support points. Scaling back now gives the required relatively open piece in $`H`$ with simple critical points, arbitrarily close to the chosen double critical parameter.

Finally the base points for infinitely many primes have an accumulation point inside degree-$`d`$ moduli with all outer criticals escaping, by the annulus and the bound on $`c`$. The limiting $`c`$ is nonzero, since at $`u=b=c=0`$ the origin is superattracting and the orbit of zero remains attracted to a fixed point throughout a neighborhood. This excludes the designated higher-period parabolics there. Use a connected open chart about the accumulation point, taking the pieces small enough to lie inside it. Any analytic exception containing those relatively open patches contains the corresponding hypersurface germs through the base points by continuation. Local finiteness and the distinct-period discriminants give exactly the contradiction of Section 10 of the main proof. The argument holds in marked space and descends off the collisions by local biholomorphisms. This proves the theorem.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
