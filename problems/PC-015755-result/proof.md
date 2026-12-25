# Sharp free-flight orders for incipient horizons of arbitrary codimension

The power and possible logarithm under the usual smooth positive-curvature assumptions, and the question of universality under strict convexity alone. No leading constant is claimed.

Write $`m=d_H`$ and $`p=d-m`$. For $`m\ge2`$ and positive curvature the order is $`t^{-p-1}`$ if $`m-1<4p`$, $`t^{-p-1}\log t`$ at equality and $`t^{-p-4p/(m-1)}`$ above it. These are upper bounds for smooth strictly convex scatterers. Strict convexity alone cannot specify a common order in general. I construct smooth periodic examples with identical dimensions but different orders. For $`m=1`$ the tail is eventually zero.

## Theorem

Work on a flat torus with a finite periodic family of solid compact strictly convex obstacles of disjoint interiors. Contact with boundaries is permitted for free affine spaces. For the probability one may discard tangencies, a null set. We use ambient Lebesgue position and uniform directions throughout, dividing by the fixed free volume at the end. Write $`\asymp`$ for two inequalities with constants depending on the fixed array. Assume the largest free lattice planes have dimension $`m<d-1`$, and all of their bases have zero volume. Put $`p=d-m`$.

For $`m\ge2`$ define

```math
L_a(t)=t^{-p}
 \begin{cases}
 t^{-1}&m-1<2ap,\\
 t^{-1}\log t&m-1=2ap,\\
 t^{-2ap/(m-1)}&m-1>2ap .
 \end{cases}
```

For $`C^2`$ boundaries,

```math
t^{-p-1}\lesssim F(t)\lesssim L_2(t).
```

If the normal curvatures at the contacts with maximal planes are positive, $`F(t)\asymp L_2(t)`$. More generally the proof gives $`L_a`$ for contacts of common order $`a`$ as specified below. Smooth examples realize every even integer $`a\ge2`$ for every $`m\ge2,p\ge2`$. For example at $`(m,p)=(9,2)`$ the respective orders for $`a=2,4`$ are $`t^{-3}\log t`$ and $`t^{-3}`$. At $`(10,2)`$ even the powers differ. Thus the strict-convexity formulation admits no universal answer just in terms of the two dimensions. For $`m=1`$ with smooth boundaries, $`F(t)=0`$ for all sufficiently large $`t`$.

As checks, $`(m,p)=(2,2)`$ gives $`t^{-3}`$, and the same argument at $`p=1`$ recovers the transition in ambient dimension six. Nothing in the proof presupposes a finite list of lower-dimensional horizons.

## 1. A fixed-radius obstruction reduces the dimension

In a fixed $`j`$-torus with dual lattice $`\Lambda^*`$, a segment $`x+s u`$, $`0\le s\le T`$, missing an open ball of radius $`r`$ satisfies

```math
\exists\,0\ne k\in\Lambda^*,\qquad r|k|\le C_j,\quad T|k\cdot u|\le C_j. \tag{1}
```

Indeed take a smooth nonnegative unit-integral bump supported in the unit ball, scale it to the missed ball and periodize. Average it along the segment with a smooth unit-integral weight supported in the open unit time interval in $`s/T`$. The average is zero. Dividing the Fourier expansion by its constant term gives 1 plus a sum whose summands are bounded for each $`N`$ by

```math
C_N(1+|(rk,Tk\cdot u)|)^{-N}.
```

If every nonzero image lattice vector has norm greater than $`R`$, the image points are $`R`$-separated. Packing disjoint radius $`R/2`$ balls in successive shells of size $`R`$ makes the sum over nonzero points $`O(R^{-N})`$ for $`N>j+2`$. This proves (1) with a uniform constant. In particular for $`j\ge2`$, unit directions with a missed ball, even with the center and initial point allowed to vary, have measure at most

```math
C\min(1,T^{-1}r^{-(j-1)}) \tag{2}
```

for $`T`$ large, $`r`$ small. Sum the equatorial widths $`C/(T|k|)`$ over $`0<|k|\le C/r`$. For $`j=1`$ the obstruction is impossible at large $`T`$ if speed is bounded below.

We show that every surviving length-$`t`$ direction lies within $`C/t`$ of one of finitely many rational $`m`$-spaces. Begin with all of space and descend. At a given rational $`j`$-space $`W`$ with $`j>m`$, suppose $`|v_{W^\perp}|\le C_W/t`$. The parallel slices are compact tori with tangent lattice $`\Lambda\cap W`$. No slice avoids obstacle interiors. In a lift, each transverse parameter therefore has a neighborhood throughout which a fixed open tangential ball is inside an obstacle. Compactness of the transverse torus gives a finite chart cover, positive minimum radius and a uniform neighborhood size (use a Lebesgue number). Coordinates in a chart are orthogonal tangent and normal coordinates with the tangent coordinate modulo its own lattice. A possible constant shift in changing charts is harmless.

For the initial fixed fraction of the flight chosen small enough using $`C_W`$, its transverse parameter stays in one such neighborhood. The projected segment in $`W`$ has to miss the corresponding fixed ball. By (1) it has scalar velocity $`O(1/t)`$ against one of finitely many nonzero dual vectors of the tangent lattice. Intersect $`W`$ with that vector's kernel, a rational hyperplane in $`W`$. This gives the induction with finitely many children at each step. It also applies to any $`m`$-space in the final list on compact sets of transverse parameters away from its free translates. In that case it costs one further angular factor $`O(t^{-1})`$ for $`m\ge2`$, and is impossible for $`m=1`$.

In particular the last argument applies separately to every surviving flight initially away from the free bases. We only need the finite list produced by the descent. Conversely every rational free $`m`$-space belongs to the list, by applying the cover to every direction of an exactly free plane, using interior avoidance, and observing that finitely many proper subspaces cannot cover a sphere.

## 2. Geometry at a maximal plane

Fix a listed $`W`$. Its transverse free set is compact. At a free translate only finitely many obstacles in local periodic charts touch it, each in one point modulo the tangent lattice by strict convexity. For a smooth boundary let $`\nu_i`$ be the inward unit normals there. They are transverse. They satisfy

```math
\max_i \nu_i\cdot y\ge c|y| \quad(y\in W^\perp). \tag{3}
```

Otherwise a nonzero direction would have nonpositive products with all these normals. A small displacement along this direction then misses every touching body strictly, including equality cases because a supporting hyperplane touches a strictly convex body in just one point. Disjoint noncontacting bodies remain disjoint by compactness. One obtains an open set of free translates, impossible by maximality and the incipient assumption. Compactness of the direction sphere gives (3).

Take the free translate as transverse zero. Write a contact in coordinates with the last coordinate inward normal and the remaining displacement $`z`$ tangential to its supporting plane. The local interior lies above the graph $`f_i(z)`$ with $`f_i(0)=0`$, $`Df_i(0)=0`$. The upper estimate uses $`f_i(z)\le C|z|^a`$, automatic at $`a=2`$ for $`C^2`$ boundaries. The matching lower estimate uses also $`f_i(z)\ge c'|z|^a`$, automatic at $`a=2`$ for positive curvature. Here $`a>1`$.

For every small nonzero transverse $`y`$ the contact supplied by (3) puts a full tangential ball in the obstacle at slice $`y`$. Consequently each free base is isolated and there are finitely many. More quantitatively, for a linear transverse path on an interval, let $`h`$ be the larger endpoint norm. At the endpoint realizing $`h`$ choose the contact in (3). On an adjacent fixed fraction of the interval the same inward component is at least $`ch/2`$, since the total change in the path is at most $`2h`$. Throughout that fraction a **fixed** $`W`$-ball of radius $`c_1 h^{1/a}`$ centered at the tangential contact coordinate is inside the body. Indeed the other components of displacement have norm at most $`c_1h^{1/a}+h`$ and we can take $`c_1`$ small. This is the upper-bound obstruction.

Conversely, with the lower graph estimate, for all slices $`|y|\le h`$ the obstacle portions lie inside the union of a fixed finite number of $`W`$-balls of radius $`C_1 h^{1/a}`$ about the contacts. This follows directly from $`f_i(z)\le h`$ at a point of the obstacle and compactness away from the contacts. Even without a lower graph estimate those radii tend uniformly to zero as $`h\downarrow0`$ by strict convexity.

## 3. The transverse integral

For the remaining directions near $`W`$, write $`b=v_{W^\perp}`$, $`|b|\le C_W/t`$, and $`v_W=\sqrt{1-|b|^2}\,u`$. Sphere measure is comparable to $`db\,d\sigma_{m-1}(u)`$ here. Around each free base take a small fixed chart. For initial transverse coordinates sufficiently near that base, the entire initial interval of length $`\eta t`$ stays in the chart and in the small contact neighborhood, for a sufficiently small fixed $`\eta>0`$. Points outside these smaller neighborhoods were treated in Section 1.

On a shell where the maximum of $`|y_0|,|y_0+\eta tb|`$ lies between $`h/2`$ and $`h`$, the cost of these transverse parameters is at most $`C t^{-p}h^{2p}`$ by the endpoint Jacobian. The ball obstruction and (2) on a subinterval of comparable length give the total upper bound

```math
C t^{-p-1}+ C t^{-p}\sum_{h=h_0\,2^{-j},\,j\ge0}
 h^{2p}\min\left(1,\frac1{t h^{(m-1)/a}}\right). \tag{4}
```

There is no penalty for selecting the subinterval, since (1) constrains velocity independently of the initial point. For $`m=1`$ any positive shell is impossible for large $`t`$ by (1), and the zero shell has ambient measure zero. For $`m\ge2`$ split at $`h=t^{-a/(m-1)}`$. The two geometric sums give exactly the upper order in the theorem, with a logarithm when the large-shell summands are constant.

## 4. A matching family of flights

Fix one maximal plane. This time use endpoints over the entire interval $`[0,t]`$. Take $`h/2<|y_0|<h`$ and $`|y_0+tb|<h/2`$, of measure comparable to $`t^{-p}h^{2p}`$. The whole transverse path stays within $`h`$. It suffices to avoid $`J`$ balls of radius $`r=C_1h^{1/a}`$ in the tangent torus. We may also use a single fixed, sufficiently small $`h`$ and suitably small fixed radius when only strict convexity is available.

For a nonzero primitive dual vector $`k`$, impose

```math
|k\cdot u|\le\epsilon_0/t,\qquad
 \operatorname{dist}(k\cdot x,k\cdot x_i\ \bmod 1)>2\epsilon_0
 \quad(1\le i\le J).
```

Here $`x`$ is the initial tangent coordinate and $`x_i`$ are the ball centers. For $`r|k|<\epsilon_0`$ these conditions ensure avoidance. Choose $`4J\epsilon_0<1/2`$. At least half the positions qualify for each such $`k`$, since the character is uniform. Already a single fixed vector at fixed small radius gives $`\gtrsim t^{-p-1}`$ for $`m\ge2`$.

For the borderline and supercritical cases we have $`m\ge4`$ in the applications. We show a joint position and direction fraction at least

```math
c\min(1,R^{m-1}/t),\qquad R=c_2/r. \tag{5}
```

Take one sign per primitive vector, with length comparable to $`R`$ and at most $`R`$, $`c_2<\epsilon_0`$. There are $`\asymp R^m`$ such vectors. For a direct lower bound use positive integer coordinates in a fixed dual basis up to a small multiple of $`R`$, with the first two coprime. A union bound for shared divisors excludes a fraction at most $`\sum_{j\ge2}j^{-2}<1`$. Discard a sufficiently small inner ball.

The mean count of successful vectors is comparable to $`S=R^{m-1}/t`$. For two different vectors ignore the position restrictions. Their angular intersection is at most $`C/(t^2|k\wedge l|)`$, since the projection of the uniform sphere onto two orthonormal coordinates has bounded density for $`m\ge4`$. For fixed $`k`$,

```math
\sum_{l\ne k}|k\wedge l|^{-1}\le C R^{m-2}.
```

Indeed all retained pairs are independent and their wedge norms are bounded below by a positive lattice constant. Within distance one of the line through $`k`$ there are $`O(R)`$ choices. In a dyadic distance range $`[s,2s]`$ for $`1\le s\lesssim R`$, packing gives $`O(Rs^{m-1})`$ choices, each contributing at most $`C/(Rs)`$. This proves the sum. The full second moment is $`O(S+S^2)`$, proving (5) by Cauchy–Schwarz.

The endpoint shells have disjoint initial positions. Sum their lower estimates with (5), obtaining the same series as (4) up to fixed factors. This proves the two-sided statement. In particular one need not sum overlapping contributions of an infinite family of smaller horizons as if they were disjoint.

## 5. Realizing the curvature distinction

Here are details ensuring that the degeneracy examples actually have the prescribed maximal planes. Take a product unit torus and the central plane $`W=\mathbb T^m\times\{0\}`$. At $`2p`$ distinct well-separated tangent coordinates place small equal $`\ell^a`$ balls with centers shifted in the normal direction by their radius along each of $`\pm e_i`$, one per coordinate and sign. Use even integer $`a\ge2`$. These strictly convex smooth bodies are mutually disjoint for small enough radius and meet $`W`$ only at their respective contacts. The graph functions there are comparable to $`|z|^a`$ by the binomial expansion of the normal root and equivalence of norms. The normals satisfy (3). Every parallel translate at nonzero distance less than some $`\beta>0`$ meets an interior. Take $`\beta<1/8`$.

We can add finitely many disjoint ordinary balls away from $`W`$ so that no entire affine plane reaching distance at least $`\beta`$ from $`W`$ survives. Here is a packing argument for this step.

* Any such free plane of positive dimension would contain a straight segment of fixed length $`\beta/4`$ staying at distance at least $`\beta/2`$ from $`W`$ and avoiding the original interiors. This family of segments is compact in its starting point and direction.
* Each segment in the family has a positive-length subsegment with positive clearance from the original closed bodies, since a segment avoiding the interiors can touch each strictly convex lift at most once and only finitely many lifts are relevant. By compactness and persistence of strict clearance one obtains a common length $`\ell>0`$ and clearance $`\delta>0`$ for these subsegments, also clear of $`W`$. Take $`\ell`$ below the injectivity radius. If the family is empty no extra balls are needed.
* In the open region at distance $`>\delta/2`$ from the old bodies and $`W`$, sample a Poisson process of intensity $`r^{-d}`$, retaining radius-$`r`$ balls only at centers with no other sampled center within $`3r`$. The retained balls are disjoint and avoid the old bodies and $`W`$ for $`r`$ small. On any fixed qualifying subsegment choose at least $`c\ell/r`$ sites separated by $`10r`$. At each site the event of exactly one center within $`r/4`$ and none else within $`4r`$ has a fixed positive probability independent of $`r`$. These events are independent across the sites and guarantee a retained center. Failure for the subsegment has probability at most $`\exp(-c'\ell/r)`$.
* Take a finite net of qualifying subsegments with sup distance at most $`r/4`$, of polynomial cardinality in $`1/r`$ by covering starting positions and directions and selecting representatives. A union bound yields a realization hitting every net member within $`r/4`$, hence every qualifying segment strictly inside a retained ball at some point. The realization is finite almost surely.

Any plane whose direction is not contained in the tangent space of $`W`$ reaches transverse distance at least $`\beta`$ by following a line with a nonzero coordinate velocity. The remaining parallel $`m`$-planes have already been blocked except $`W`$. Thus the sole maximal plane survives and is incipient, with exactly the prescribed contacts. This proves realizability and the claimed nonuniversality within smooth strictly convex arrays.

## Numerical checks

The verification checks the shell sums with rational arithmetic, finite primitive lattice counts, and the geometry at a family of power contacts. These are tests of intermediate identities. The infinite-volume direction estimate and existence of the blocker packing follow from the proof above.

## Context and sources

Dettmann poses the non-principal case in Open Problem 1 of arXiv:1402.7010. Nándori, Szász and Varjú prove the principal result in arXiv:1210.2231. The proof below gives a finite Fourier reduction, a codimension-dependent threshold and examples demonstrating why the curvature qualification matters.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15755) · [arXiv 1402.7010](https://arxiv.org/abs/1402.7010) · [arXiv 1210.2231](https://arxiv.org/abs/1210.2231)
