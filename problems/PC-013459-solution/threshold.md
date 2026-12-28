# Sharp mass-loss exponent for Lipschitz test potentials

Let $`T`$ be a positive closed current of bidimension $`(p,p)`$, so its plaques have complex dimension $`p`$. Fix $`2\le q\le p`$ and write

```math
S=dd^cu_1\wedge\cdots\wedge dd^cu_q
```

with locally Lipschitz plurisubharmonic potentials. All statements are local. The meaning of a plaque product on open cubes is the one in the [counterexample](proof.md).

* On a nested dyadic grid satisfying the interior condition below, a discarded mass $`o(r^q)`$ suffices for convergence. At $`O(r^q)`$ the missed trace measure is concentrated where **all** the $`u_i`$ fail real differentiability. In particular one $`C^1`$ potential suffices at this endpoint.
* For every $`p\ge q\ge2`$ and every complex codimension $`c\ge1`$, there is a woven counterexample at $`O(r^q)`$, with all test potentials Lipschitz. Its obstruction applies to every local subordinate web. There is an optimal captured fraction $`\tau\in(0,1)`$, attained by a nested approximation.
* In these examples on grids transverse in the sense of Section 4, every such approximation has discarded mass at least a constant times $`r^q`$ on a fixed interior region, at every sufficiently small mesh.

The first assertion makes the grid hypothesis explicit. As in [Dujardin, Section 1.3](https://arxiv.org/pdf/2109.04185#page=5), freedom to choose the subdivision matters. In the examples the product obstruction itself requires no genericity.

## 1. Interior estimate and convergence

Let $`\beta`$ be the Euclidean Kähler form. For positive currents use trace masses with the corresponding powers of $`\beta`$. Put $`\mu=T\wedge S\wedge\beta^{p-q}`$. Suppose $`T_m\uparrow T`$ in the positive order, with $`T_m`$ uniformly geometric in the open cubes of a fixed translated nested dyadic grid of mesh $`r=2^{-m}`$. Assume $`\mu`$ gives zero mass to grid faces and for $`\mu`$-almost every point the limiting lower frequency of visits to the concentric half-side subcubes is at least some $`\gamma>0`$. This holds for almost every translation of the entire grid. For each fixed point and uniform translation modulo one the visits have frequency $`2^{-2k}`$ in ambient complex dimension $`k`$, by the binary digits of the translation relative to that point. Indeed the middle half corresponds to digit pairs 01 and 10, and splitting into even and odd times gives independent trials within each subsequence. Apply Fubini to the fixed locally finite $`\mu`$, also for the countably many faces. Thus if the approximation estimate is available on almost every such translate one can choose a grid as required.

Inside an open cube $`P`$ write $`U=T-T_m`$. It is positive and closed there. Let $`P'`$ be a concentric inner cube obtained by removing a fixed fraction of the side at each end. For any real affine functions $`a_i`$,

```math
\int_{P'} U\wedge S\wedge\beta^{p-q}
 \le C r^{-2q}\prod_{i=1}^q\|u_i-a_i\|_{L^\infty(P)}
                   \int_P U\wedge\beta^p .                         \tag{1}
```

Indeed take $`q`$ nested cutoffs, each equal to one on the preceding support, starting with one equal to one on $`P'`$, with complex Hessians bounded in both directions by $`Cr^{-2}\beta`$. Move $`dd^c`$ from one potential onto its cutoff by closedness of the remaining factors. The affine function has zero complex Hessian. Bound by the supremum and the indicated positive form, and repeat. These integrations by parts are also the defining local recursion for the products with continuous potentials. The constant depends on the inner fraction and dimensions. This is the local Chern–Levine–Nirenberg estimate with the affine parts subtracted.

On the open cubes the products are positive, bounded above by $`T\wedge S`$, and increase off all faces by refinement and positivity. Extend them by zero to the faces. The face hypothesis thus gives an increasing limit, with residual trace measure $`\rho`$ satisfying $`0\le \rho\le\mu`$. On any cube at stage $`m`$ we have $`\rho\le U\wedge S\wedge\beta^{p-q}`$. Write $`F_m`$ for the union of half-side inner cubes. For any relatively compact region $`K`$ and Borel set $`A\subset K`$, Fatou gives

```math
\gamma \rho(A)\le\liminf_{N\to\infty}
  \frac1N\sum_{m=1}^N \rho(A\cap F_m).                              \tag{2}
```

For large $`m`$ the cubes meeting $`K`$ lie in a fixed slightly larger relatively compact region $`K'`$. Subtract constants in (1). The right side after summing for one mesh is bounded by $`Cr^{-q}M_{K'}(T-T_m)`$. This tends to zero under the little-oh hypothesis. Equation (2) then gives $`\rho=0`$, which also gives equality of the positive currents.

At the big-oh endpoint fix $`i`$ and $`\eta>0`$. Use the subset of differentiability points of $`u_i`$ in $`K`$ where at every mesh $`m\ge m_0`$ its affine tangent at the point approximates it within $`\eta r`$ throughout the containing cube. Ignore all faces. These measurable sets increase with $`m_0`$ to the differentiability set up to faces. In each cube meeting this subset choose one such tangent and subtract constants for the other factors. Now (1) bounds the one-mesh sum by $`C\eta`$ for large $`m`$. By (2) the residual mass of the subset is at most $`C\eta/\gamma`$, uniformly in $`m_0`$. Take the increasing union and then let $`\eta`$ tend to zero. Repeat for the finitely many $`i`$. This proves the concentration assertion, with differentiability measured at the points carrying the product, even when that product is singular.

## 2. A convex profile in every needed dimension

Set $`d=q+1\ge3`$. We need the properties in Section 1 of the [proof](proof.md) on $`S^{d-1}`$, including local representations with smooth strictly positive densities. Here is a dimension-independent construction using the cosine transform

```math
C\nu(x)=\int |u\cdot x|\,d\nu(u).
```

For background on Weil's local characterization problem see [Ryabogin and Zvavitch, Sections 5–6](https://www.math.kent.edu/~zvavitch/lectPoland_4_6_2014.pdf#page=37). Only agreement near each single direction and its antipode is required here.

Write $`dA`$ for sphere area. The transform on smooth even densities is invertible onto the smooth even functions on the sphere, and it is injective on even finite signed measures. To verify both facts, apply $`\Delta_{S^{d-1}}+(d-1)`$ to $`|u\cdot x|`$ on the sphere. The result is twice equatorial measure, by the normal derivative jump. Integration over the equator acts on a harmonic of degree $`l`$ by

```math
|S^{d-2}|\frac{C_l^\lambda(0)}{C_l^\lambda(1)},\qquad
 \lambda=(d-2)/2 ,
```

as follows by averaging the harmonic around the evaluation axis to get the normalized zonal harmonic. Here $`C_l^\lambda`$ denotes a Gegenbauer polynomial. At $`l=2j`$ the numerator is $`(-1)^j(\lambda)_j/j!`$ and the denominator is $`(2\lambda)_{2j}/(2j)!`$, with rising factorials. Thus the cosine multiplier is twice this equatorial multiplier divided by $`d-1-l(l+d-2)`$. On even degrees it is nonzero with at most polynomial growth of its reciprocal by the gamma ratios. Smooth harmonic coefficients decay faster than any power, so division gives a smooth inverse. Testing against harmonics and using density gives injectivity for even measures.

Fix a pole $`e`$. For every $`v`$ we find a smooth even $`g`$ with $`g(e)>0`$ and $`C(g\,dA)=0`$ near $`v`$.

* If $`v`$ is not a pole, choose a rotation fixing $`e`$ and moving $`v`$ to $`v'\ne\pm v`$, possible since $`d\ge3`$. Split the constant function one into two smooth even functions vanishing respectively near $`\{\pm v\}`$ and $`\{\pm v'\}`$ by a cutoff. Their inverse densities sum to a positive constant. One is positive at $`e`$. If it is the second, rotate back, preserving its value at $`e`$.
* At a pole take a rotationally symmetric smooth bump supported in a small cap around $`e`$, positive at $`e`$. Subtract a multiple of a nonnegative nonzero rotationally symmetric bump in an annulus inside the cap so that the vector first moment on the cap is zero. The moments are along the axis so one scalar suffices. Reflect evenly onto the opposite cap. For arguments near $`e`$ the sign of the scalar product is fixed on each cap, giving the required vanishing.

Start from $`w_0(u)=1-(u\cdot e)^2`$. As in Section 6 of the proof, $`w_0+\delta g`$ is strictly positive for small $`\delta>0`$ depending on the patch. Take finitely many patches covering the sphere and subtract the same sufficiently small $`\epsilon>0`$ from every modified density. Their transforms give the local positive representations of

```math
h=C((w_0-\epsilon)dA).
```

The resulting profile is positive on the sphere, even, homogeneous of degree one and convex by checking lines off the origin locally and lines through it directly. Its global signed density is negative near both poles. Injectivity precludes any positive representation after even symmetrization.

## 3. Counterexamples and the exact best fraction

First work on a box in $`\mathbb C^d`$, with $`z=x+iy`$. Use $`T=dd^ch(x)`$, $`B=dd^c|x|`$, $`S=B^{d-1}`$ and $`E=\{x=0\}`$. Set $`m_0=\int (w_0-\epsilon)\,dA`$ and define

```math
\tau=\frac1{m_0}\max\{\nu(S^{d-1}) :
    \nu\ge0\text{ even},\quad h-C\nu\text{ convex}\}.               \tag{3}
```

The spherical mean of a cosine transform is a fixed positive multiple of total mass, so admissible masses are bounded by $`m_0`$. Weak compactness and closure of the defining inequalities give a maximizer $`\nu_*`$. Equality with $`m_0`$ would force the continuous nonnegative difference to vanish by its mean, which is impossible. A small positive constant density is admissible, since the local densities have a common strictly positive lower bound on the finite cover, and the residual profile is again convex by the line test. Thus $`0<\tau<1`$.

The argument of Sections 2–5 of the proof applies with $`d`$ directions. We detail the dimension changes.

1. The trace density is $`O(1/|x|)`$ and the tube $`|x|\le Cr`$ costs $`O(r^{d-1})=O(r^q)`$. Off this tube the same finite cone cover gives whole hyperplane webs on cubes. The bound follows from their diameter and is uniform under shifts.
2. The product of $`d`$ elementary currents $`dd^c|u_i\cdot x|`$ is a positive constant times $`|\det(u_1,\ldots,u_d)|\delta_0(dx)\,dy`$. Independent directions give this by change of variables, dependent ones by regularizing in each scalar variable. Approximating positive angular measures discretely gives the integrated identity by local uniform convergence of the potentials, and subtraction permits a signed first measure. In particular $`T\wedge S=c_d m_0\delta_0(dx)\,dy`$ for some $`c_d>0`$, by rotation invariance in the last $`d-1`$ directions.
3. Every subordinate web near $`E`$ has the real radial vector tangent almost everywhere on almost every plaque. For a holomorphic conormal $`a`$ the identity $`a(z)\cdot(z+\bar z)=0`$ differentiated in conjugate tangent directions forces the projective normal to be real and hence constant. Thus each component is a hyperplane $`u\cdot z=ib`$ with $`u`$ real. On a smaller convex box the averaging of Section 5 gives the real Hessian of a cosine transform with nonnegative generating measure. In the slice integral defining that measure use $`(d-1)`$-dimensional area. The domination by $`T`$ gives exactly the convexity requirement in (3). The regularizations of $`|x|`$ are independent of $`y`$, so the averaging also commutes with the mixed product. Thus every subordinate web contributes at most $`\tau T\wedge S`$ locally. Away from $`E`$ the product vanishes by positivity.
4. To attain the bound retain $`T`$ on the good cubes off the tube as in the proof. In every other cube retain $`dd^c C\nu_*(x)`$, a global hyperplane web subordinate to $`T`$. A good cube has only good children under dyadic refinement. This is an increasing approximation with the same loss estimate. On a translate whose faces have zero trace mass for $`T`$ and $`T\wedge S`$ the product at every stage is precisely $`\tau T\wedge S`$. All cubes meeting $`E`$ use the maximizing web.

For $`p>q`$, take the pullback under projection from the product with a box in $`\mathbb C^{p-q}`$. Any subordinate hypersurface web has all the extra complex directions tangent by the same zero-contraction argument. Its local components extend along those directions and the preceding hyperplane argument gives the same bound. The product is the pullback of the one already calculated. For codimension $`c>1`$, push forward under the inclusion obtained by adjoining $`c-1`$ zero complex coordinates, and use test potentials independent of the new coordinates. Every subordinate plaque lies in that subspace by positivity of the trace. Smooth approximation of the test potentials gives the product by pushforward. These operations preserve the exponent and optimal fraction. The construction works on translated product grids avoiding faces of positive trace mass. More general orientations work by the same diameter estimate. We make no disjointness assertion about the plaques.

## 4. Lower bound on discarded mass

In the examples, the product trace $`\mu`$ is constant times ordinary volume along the affine singular locus inside the supporting subspace. Take a grid orientation for which every grid coordinate is nonconstant on this locus. Fix a compact rectangular patch there of positive volume strictly inside the domain. For each coordinate the fraction of the patch within distance $`\theta r`$ of its periodic face planes is $`O(\theta+r)`$ uniformly in translation. This follows by integrating the bounded projection density of the patch against the indicator of those strips. Choose $`\theta>0`$ small enough that the union over the finitely many coordinates misses at least half of the patch for all small $`r`$.

On that remaining part, every subordinate approximation misses at least $`1-\tau`$ of the product by Section 3. Apply (1) to the inner cubes with margin $`\theta r`$ and sum, using the Lipschitz estimates. A fixed positive mass is bounded by $`Cr^{-q}M_{K'}(T-T^r)`$, proving the lower bound. Together with the explicit upper construction this gives the asserted sharp exponent.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
