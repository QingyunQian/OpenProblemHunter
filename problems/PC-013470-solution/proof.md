# No wandering near a transversely superattracting projective line

**Theorem.** Under the hypotheses of the question, every Fatou component meeting the basin of $`L`$ is preperiodic.

The mechanism is a comparison of **local degrees**, without a preserved fibration. In long fixed blocks, the transverse order grows without bound, whereas the local degree along $`L`$ stays bounded outside traps for superattracting cycles. We will use this twice. It prevents a whole open patch from collapsing too fast in projection. It then lets us follow a chosen orbit on $`L`$ from a graph in an image of the patch.

The [extension to invariant curves](curves.md) also identifies the periodic Fatou components in the basin, including for this projective line. Periodic components correspond bijectively with their one-dimensional counterparts and least periods agree.

## 1. Setup and constants

Let $`f=F|_L`$. This is a rational map of the given degree $`d\ge2`$, by restricting the homogeneous polynomials with no base point to the line. The endomorphism is finite and open. Indeed it cannot contract a curve since the hyperplane bundle pulls back to $`\mathcal O(d)`$, and a finite holomorphic map between manifolds of the same dimension is open. The Fatou set is forward invariant. For example, equicontinuity of the iterates at a point implies equicontinuity at its image by taking lifts in arbitrarily small open neighborhoods of that point. Normality follows from local equicontinuity and compactness of the target. Passing to a positive iterate preserves the Fatou set by separating the finitely many residue classes of iterates.

Use linear projection $`\pi`$ to $`L`$ from a point off $`L`$, only in a small tube about $`L`$. Use local coordinates $`(u,v)`$ where $`u`$ is a coordinate of $`\pi`$ and $`v=0`$ defines $`L`$. One can use unitary spherical charts centered at any chosen point of $`L`$, with uniform bounds on smaller fixed radii. For example in coordinates $`L=\{Z_2=0\}`$ rotate $`(Z_0,Z_1)`$ unitarily and use the ratios to the first rotated coordinate. Then $`|v|`$ is uniformly comparable to $`h=\operatorname{dist}(\cdot,L)`$. The transverse hypothesis and compactness give

```math
h(Fp)\le C h(p)^2
```

in a forward invariant small tube. There is no restriction on the dependence of either new coordinate on both old ones.

Assume there is a wandering component meeting this basin. Take a sufficiently late image, and within it a ball $`W`$ with closure in the Fatou set and so close to $`L`$ that for $`G=F^m`$,

```math
h(G^n p)\le \exp(-Q^n),\qquad Q=2^m,\quad p\in W,\quad n\ge0.
\tag{1}
```

This follows by iteration of the quadratic estimate, after reducing the initial tube. Every forward image of $`W`$ is open and lies in a wandering component.

Let $`S`$ be the union of cycles of $`f`$ containing a critical point. This is a finite set, possibly empty. Each such cycle attracts also in the surface, since both eigenvalues of the return derivative are zero. Choose $`\eta>0`$ sufficiently small that points sufficiently close in the surface to the closed $`2\eta`$-neighborhood of $`S`$ on the line are in the union of the immediate attracting basins of these cycles. Use no exclusion if $`S`$ is empty. Put

```math
D=\prod_{c\in\operatorname{Crit}(f)}\deg_c f.
```

Choose $`m`$ and real numbers $`B,A`$ so that

```math
D<B<A<Q=2^m.
```

All these constants are fixed from now on. Let $`R=f^m`$ and

```math
K=\{x\in L:\operatorname{dist}(f^i x,S)\ge\eta,\ 0\le i<m\}.
```

Every $`x\in K`$ satisfies $`\deg_x R\le D`$. A critical point repeated in this finite list would itself be periodic. There is no condition on near returns of critical points.

Two consequences will be used. First, for all large $`n`$ the projection of every point of $`G^n(W)`$ is in $`K`$. Otherwise a bounded number of further iterates enters an attracting trap by (1) and uniform continuity. Second, if at a later stage we follow an orbit on $`L`$ and reach a point outside $`K`$ within sufficiently small error, we can stop there with the same contradiction. These tolerances are uniform since $`m`$ is fixed.

## 2. A finite shooting lemma

Use coordinates centered at $`x_j\in L`$ at time $`j`$, for $`0\le j\le N`$. Suppose $`x_j\in K`$ for $`j<N`$ and $`x_{j+1}`$ is very close to $`R(x_j)`$ as specified below. Write

```math
P_j(u)=\text{coordinate of }R(u)\text{ in the next chart}.
```

For small fixed chart radii, the first coordinate of $`G`$ has the form $`P_j(u)+O(h)`$, with a uniform constant. The second coordinate may depend on $`u`$.

**Choice of boundaries.** There are uniform constants $`c_0,r_*>0`$ such that for $`0<r<r_*`$, if $`|P_j(0)|<c_0 r^D`$, there is $`\rho\in[r,2r]`$ with

```math
\min_{|u|=\rho}|P_j(u)|\ge 4c_0 r^D.
\tag{2}
```

On this disk $`P_j`$ takes each value $`|\zeta|<2c_0 r^D`$ between one and $`D`$ times counting multiplicity. Here and below the local coordinates are centered at zero.

To check uniformity, consider a convergent sequence of centers and unitary frames with $`r\to0`$ and $`|P_j(0)|=O(r^D)`$. The limiting holomorphic function has a zero of order $`k\le D`$ at zero. In a fixed small disk the functions factor as a nonvanishing factor uniformly bounded below times $`k`$ linear factors from their zeros, by the argument principle and the minimum principle applied after division. Some circle of radius in $`[r,2r]`$ stays at distance at least $`r/(4D+4)`$ from all those zeros, by deleting intervals about their moduli. This gives a positive uniform lower bound times $`r^D`$ along the sequence. Equivalently one can argue by contradiction with both $`c_0`$ and $`r_*`$ tending to zero. The count is at most $`D`$ by the same factorization and Rouché's theorem, and is positive since the value at zero is in the target disk and no boundary value is there.

Take

```math
r_j=\exp(-H B^j)
```

with $`H`$ sufficiently large that $`2r_{j+1}<c_0 r_j^D`$ and the disks are within the charts. Require $`|P_j(0)|<c_0r_j^D`$ for $`j<N`$. Choose radii $`\rho_j`$ as in (2), and $`\rho_N=r_N`$. Let $`U_j=\{|u|<\rho_j\}`$. Start from a holomorphic graph $`v=v(u)`$ over a neighborhood of $`\overline U_0`$. Suppose its transverse size is small enough that for the homotopy $`v=\tau v(u)`$, $`0\le\tau\le1`$, the error in the first coordinate at step $`j`$ is less than $`c_0r_j^D`$ whenever the orbit has stayed in the indicated closed disks through time $`j`$. This is just a bound on height, verified below.

**Claim.** For every such graph the map from initial parameters staying in $`U_j`$ through time $`N`$ to the last projected parameter $`u_N\in U_N`$ is proper, and each target has between one and $`D^N`$ inverse images counting multiplicity.

Indeed, if any intermediate parameter including the initial one is on its boundary, the next one is outside its closed disk by (2). Thus a limit with final coordinate in a compact subset of $`U_N`$ cannot escape through a boundary. This proves properness, also uniformly in $`\tau`$. In one complex variable the count of roots for a fixed final target is constant in the homotopy. To spell this out, the roots satisfying the itinerary form a compact analytic fiber inside the open parameter domain, hence are finite. A constant component mapping to the target would contradict compactness of the fiber. Enclose the finitely many roots in small disjoint disks with the strict intermediate inclusions. The argument principle preserves the count there for nearby $`\tau`$, and compactness rules out additional roots elsewhere. This includes the possibility of an empty fiber. At $`\tau=0`$ one is on the invariant line. Counting backwards disk by disk using (2) gives the asserted bounds. This argument contracts only the initial graph, and uses the actual coupled dynamics at all later times.

For an infinite list of centers satisfying the bounds, one obtains an orbit in the initial graph with projected coordinates of modulus at most $`2r_j`$ for every $`j`$. Apply the finite claim with final target zero and take an accumulation point of the initial parameters. We use closed bounds in passing to this limit.

## 3. Some projected images have definite size on the relevant scale

Take a smaller concentric ball $`W'\Subset W`$. We claim that for infinitely many $`n`$,

```math
\operatorname{diam}\pi G^n(W')\ \ge\ \exp(-A^n).
\tag{3}
```

Assume otherwise. Fix $`p\in W'`$ and start at a large time $`n_0`$. Use in Section 2 the centers $`x_j=\pi G^{n_0+j}p`$ and a fixed large $`H`$. These centers are in $`K`$. Their one-step discrepancies are $`O(\exp(-Q^{n_0+j}))`$, by (1).

At time $`n_0`$ take the **constant** graph at the normal coordinate of $`G^{n_0}p`$ over the initial disk of Section 2. All homotopy graphs have initial height at most $`C_1\exp(-Q^{n_0})`$. Iterating the normal estimate, at time $`j`$ their height is at most

```math
\exp(-\tfrac12 Q^{n_0}Q^j)
\tag{4}
```

for large $`n_0`$. This bound applies independently of tangential behavior. Since $`Q>B`$, the boundary error requirements of Section 2 hold simultaneously for all $`j`$. Reduce the initial chart radius if necessary to work in the unit disk. Since $`G^{n_0}(W')`$ is open, the actual constant graph over some fixed disk $`|u|<\beta`$ about zero lies in that image. We may take $`\beta<\rho_0`$ using a common lower bound on the initial radii. There is no quantitative lower bound required on $`\beta`$.

Under the supposition that (3) fails eventually, this subdisk stays in the prescribed disks for **all** times. In coordinates the displacement from the center is at most $`C_2\exp(-A^{n_0+j})<r_j`$ for every $`j`$, since $`A>B`$ and $`n_0`$ is large. For each $`N`$ on the component of the parameter domain containing this subdisk, the function $`g_N=u_N/\rho_N`$ is a proper map to the unit disk of degree at most $`D^N`$. In particular

```math
\sup_{|u|\le\beta/2}|g_N(u)|\ \ge\ (\beta/4)^{D^N}.
\tag{5}
```

Indeed, with zeros $`a_i`$ counted with multiplicity on that component, $`|g_N|\ge\prod_i |(u-a_i)/2|`$ there. Apply the maximum principle to the product divided by $`g_N`$, removing its singularities and using that $`|g_N|`$ tends to 1 at the boundary. The logarithmic mean of each factor on the circle of radius $`\beta/2`$ is at least $`\log(\beta/4)`$. This proves (5) without any assumption on the shape of the component.

On the other hand the same supremum is bounded by

```math
C_2\exp(-A^{n_0+N}+H B^N).
```

For fixed $`n_0,\beta`$ this contradicts (5) as $`N\to\infty`$, proving (3).

### From diameter to a graph

We may choose the original ball sufficiently small that the projections of $`G^n(W)`$ lie in spherical charts of bounded coordinate size, centered at the projection of the image of its center. This follows by equicontinuity at that center and (1). Use Euclidean ball coordinates on the source. For each of the times in (3), the projected holomorphic function has a directional derivative of modulus at least $`c\exp(-A^n)`$ somewhere in $`W'`$ by integration along a segment. Restrict to a complex disk in that direction of fixed radius still in $`W`$. The one-variable inverse disk estimate gives a holomorphic branch over a round disk of radius at least $`c'\exp(-A^n)`$ in the projection. Composing the branch with $`G^n`$ gives a graph in $`G^n(W)`$.

For completeness, for a scalar holomorphic function $`g`$ on a neighborhood of the closed unit disk maximize $`(1-|z|)|g'(z)|`$ at $`z_*`$. On the disk of radius $`(1-|z_*|)/2`$ about $`z_*`$ the derivative has modulus at most $`2|g'(z_*)|`$. Cauchy's estimate on a sufficiently small fixed fraction of this disk bounds $`|g'-g'(z_*)|`$ by $`|g'(z_*)|/2`$. Integrating along segments gives injectivity there and a boundary distance from the image center bounded below by a constant times $`|g'(0)|`$. Rescale to the source disk. All spherical coordinate changes on the smaller chart regions have uniform comparison constants.

## 4. Following an exact orbit

Choose $`n`$ as above arbitrarily large. Pick $`y`$ in the middle half of the projection disk of the graph. We specify which $`y`$ below. Use $`x_j=R^j y`$ up to the first point outside $`K`$, or forever if there is none. Use

```math
H=2A^n,\qquad r_j=\exp(-2A^n B^j).
```

The graph covers the required initial closed disk with room, even after recentering. The initial height in the homotopy is $`O(\exp(-Q^n))`$ by (1), so (4) holds with $`n`$ in place of $`n_0`$. For large $`n`$ this is sufficiently small uniformly in $`j`$, since $`Q>A`$ and $`Q>B`$. The center discrepancies vanish identically.

If $`x_0\notin K`$ the graph over $`y`$ itself enters an attracting trap. If there is a first exit at a positive time $`N`$, shoot to the target zero then. The resulting point at time $`N`$ is also sufficiently close to an attracting trap as in Section 1. Both are impossible. Otherwise the infinite assertion gives $`q\in G^n(W)`$ with

```math
\operatorname{dist}(G^j q,R^j y)\le C_3\exp(-2A^n B^j),\qquad j\ge0.
\tag{6}
```

Because $`m`$ is fixed, this also gives faster than exponential closeness for the intermediate $`F`$-iterates, by a fixed Lipschitz bound for $`F^i`$, $`0\le i<m`$.

## 5. One-dimensional alternatives

If the middle half disk meets $`J(f)`$, choose there a repelling periodic point $`y`$ of $`f`$ by density. A return iterate of $`F`$ has eigenvalues of moduli greater than one and zero at $`y`$ (one of each). By (6) the orbit of $`q`$ under that return converges to $`y`$. This is impossible for a Fatou point. Indeed, by equicontinuity a neighborhood would, after a sufficiently late return, remain in a small chart about $`y`$ under all subsequent returns. Its late image is open. In diagonal coordinates the derivative of the return expands a fixed narrow cone around the expanding direction by a uniform factor greater than one and maps it into itself throughout that chart, by continuity. Hence derivatives of the iterates on an open set staying there grow unboundedly, contradicting the Cauchy estimates in the bounded chart.

Otherwise choose $`y`$ in the disk in the one-dimensional Fatou set. By Sullivan's theorem and Fatou's classification its orbit eventually belongs to an attracting basin, a parabolic basin or a rotation domain for a return iterate. We give the ambient checks to make explicit why each choice contradicts wandering. Below one can discard an initial segment and take a further fixed return iterate, since (6) also applies at intermediate times.

* **Attraction.** The return has both multipliers inside the unit circle. The lifted orbit enters an attracting neighborhood and hence a periodic Fatou component.
* **Rotation.** In a disk or round annulus coordinate the return on the line is multiplication by a unit scalar. The exact orbit lies on a compact rotation circle, possibly a fixed center. Take two nested rotation-invariant subdisks or subannuli compact in the domain, with this circle inside the smaller one. In a tube over the larger region the projected rotation-coordinate error per return is $`O(h)`$, by the coordinate estimate and compactness. Its sum can be made smaller than the gap between the boundaries by starting at sufficiently small height. Thus an open connected tube over the smaller region stays over the larger one at all returns, with height uniformly small. This is a normality region, since the return images lie in a bounded part of an affine chart (choose a point of $`L`$ outside the larger closure to be its point at infinity on $`L`$). The tube meets its return image on $`L`$ and therefore belongs to a periodic component. By (6) the lifted orbit enters it.
* **Parabolic attraction.** Take a return killing the root of unity multiplier at the parabolic point. In local coordinates it has the form

```math
u'=u+a u^{k+1}+O(u^{k+2})+O(v),\qquad v'=O(v^2),\qquad k\ge1,\quad a\ne0.
```

Put $`Z=-1/(ka u^k)`$. In the region $`\operatorname{Re}Z>M_0`$, $`|v|<|u|^{k+2}`$ one has $`Z'=Z+1+O(|u|)`$ and $`u'/u=1+O(u^k)`$. For large $`M_0`$ the inequality for the normal coordinate is preserved since $`v'=O(|u|^{2k+4})`$. The real part of $`Z`$ increases by at least $`1/2`$. Thus this open region is forward invariant and converges locally uniformly to the parabolic point. It has finitely many connected sectors, hence belongs to finitely many Fatou components. On the line an orbit in the attracting parabolic basin tending to the point has $`Z_j/j\to1`$, by the same expansion and averaging the increments. Its $`|u_j|`$ is comparable to $`j^{-1/k}`$. The error in (6) is smaller than every inverse power of $`j`$, so the lifted orbit enters the indicated region and visits only finitely many components thereafter under the return.

In each case we obtain an impossibility for a point in the forward images of a wandering component. This proves the theorem, including the case of a regular polynomial map at infinity. No identification of a two-dimensional component with a single component of its slice was used.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
