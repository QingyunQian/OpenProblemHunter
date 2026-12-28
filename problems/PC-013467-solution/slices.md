# Full dimension along lines through the bifurcation point

We strengthen the [full component result](proof.md) in two ways. We use the term *bifurcation on a line* for failure of weak stability in the restricted family. It implies ambient bifurcation, and the converse for a particular line is not assumed.

**Theorem.** Let $`m`$ denote the complex parameter dimension. Use any fixed holomorphic parameter coordinates centered at a bifurcation point $`o`$.

1. In a holomorphic family of polynomial automorphisms of fixed dynamical degree $`d\ge2`$ with $`|J|<1`$, the bifurcation locus of the family has Hausdorff dimension $`2m`$ in every neighborhood of $`o`$. This includes restricted families, with bifurcation tested in the family itself. The same holds for $`|J|>1`$ by inversion.
2. In this setting, if $`m\ge2`$, outside a set of directions of Hausdorff dimension at most $`2m-4`$ in $`\mathbb P^{m-1}`$, the bifurcation locus **on the line through $`o`$** has dimension two in every neighborhood of $`o`$ on that line.
3. In a full coefficient component at $`|J(o)|=1`$, the same line assertion holds with exceptional dimension at most $`2m-3`$. In particular it still holds for almost every direction.

The exceptional directions are allowed to depend on the point and on the chart. The last assertion uses the full component. No dimension conclusion is being drawn here for an arbitrary family confined to $`|J|=1`$.

## 1. From a collision to an isolated tangency

For the first assertion, the [localized continuation theorem for PC-13466](https://github.com/QingyunQian/OpenProblemHunter/blob/169f90414fd057cbe210dc7a1c2b049b60ae3663/problems/PC-013466-solution/window.md), with identical source and destination saddle, supplies in every small neighborhood an isolated-in-phase homoclinic contact approached by transverse hits in the joint parameter and graph coordinates. The distinction in [Dujardin, Remark 3.2](https://arxiv.org/pdf/2306.08160) matters. A persistent multiple branch might coexist with splitting sheets. Here is a way to remove that possibility for the particular tangency used in the dimension argument.

On a parameter disk through the collision write the stable branch as $`x=0`$ and the unstable branch as $`x=f(t,y)`$, with the collision at $`t=y=0`$. Take a fixed small $`y`$ disk isolating the zero, of multiplicity $`a\ge2`$. Choose the parameter direction so that for $`0<|t|\le r`$ the $`a`$ roots have a constant number $`b\ge2`$ of distinct locations. Indeed take a line on which the discriminant of the reduced Weierstrass polynomial does not vanish identically. The existence of a separating simple sheet implies at least two distinct locations generically, since otherwise one repeated factor would account for the entire central multiplicity. We shrink both disks as needed.

There are other stable disks of the same saddle given by $`x=g_j(t,y)`$, disjoint from $`x=0`$, holomorphic on slightly enlarged fixed disks and tending uniformly to zero. To see this, choose a transverse homoclinic point for the saddle and a small stable disk through it. They persist on a neighborhood of the parameter. The backward return iterates of this disk approach the local stable disk by the inclination lemma, then a fixed number of further backward returns gives the required approximation to our specified stable patch. One can work uniformly on the enlarged parameter disk. In local coordinates straighten the two axes and take a piece of the original disk crossing the unstable axis transversely after finitely many backward iterates. The backward graph transform over the stable axis restricts to a fixed smaller base disk once its projection has grown to that size. Its transverse coordinates contract uniformly there, by the strict saddle estimates on a small box. Each graph is obtained by implicit inversion of the expanding coordinate with the branch selected by the crossing, hence holomorphically in all parameters. In the intrinsic stable coordinate, take the initial disk compactly away from zero. Its backward iterates go uniformly to infinity, so the approximating disks are disjoint from the original bounded patch by injectivity. This gives nonvanishing of $`g_j`$.

For any sufficiently small graph $`g`$ let $`D_g(t)`$ be the discriminant of the monic degree-$`a`$ polynomial of the roots of $`f(t,\cdot)-g(t,\cdot)`$ in the disk. Its coefficients are holomorphic by the argument principle and Newton identities. The boundary in $`y`$ is uniformly free of roots. We show $`D_{g_j}`$ has an isolated zero in $`|t|<r`$.

First take $`g=\epsilon>0`$ constant and small. At $`t=0`$, $`|D_\epsilon(0)|`$ is comparable to $`\epsilon^{a-1}`$. On $`|t|=r`$ it is comparable uniformly to $`\epsilon^{a-b}`$. Indeed a cluster at a zero of multiplicity $`h`$ is reduced to a local $`h`$-th power by taking a root of its nonvanishing unit. The $`h`$ solutions of the displaced equation have pair distances comparable to $`\epsilon^{1/h}`$, contributing exponent $`h-1`$ to the squared Vandermonde product. Different clusters are uniformly separated. On the peripheral circle these estimates use a finite cover by local root charts, since the distinct locations there do not collide. Since $`a-b<a-1`$, the minimum modulus principle forces a zero inside. The number of zeros counted with multiplicity is positive and finite.

For large $`j`$ deform $`\epsilon`$ to $`g_j`$ by

```math
g_\theta=\exp((1-\theta)\log\epsilon+\theta\log g_j),\qquad 0\le\theta\le1 ,
```

using a holomorphic logarithm on the product of disks. All these functions are uniformly small and nonzero. For $`|t|=r`$ and $`y`$ in the smaller disk,

```math
|\partial_y g_\theta/g_\theta|
 \le C\log(1/|g_\theta|).
```

This follows from the interior gradient bound for the positive harmonic function $`-\log|g_\theta|`$ in $`y`$. At a root of $`f=g_\theta`$ near a cluster of multiplicity $`h`$, the logarithmic derivative of $`f`$ is $`h/(y-y_i)`$ plus a bounded function. Its modulus is at least $`c|g_\theta|^{-1/h}`$. The estimates are uniform by the same finite cover. For sufficiently small offsets the derivatives cannot agree, so $`D_{g_\theta}`$ never vanishes on the peripheral circle. The argument principle now gives the required zero for $`g_j`$.

This new homoclinic contact is isolated in parameter on the disk, with all the corresponding nearby intersections transverse at generic nearby parameters. It satisfies the nonpersistence hypothesis of [Dujardin, Corollary A.2](https://arxiv.org/pdf/2306.08160), which gives arbitrarily close a quadratic homoclinic tangency with nonzero unfolding speed in this disk. The argument does not require the resulting saddle to be the original one.

Sections 2–5 of the main proof now apply. Their input is precisely an unfolding on a transverse complex disk with strict dissipation. For $`m>1`$ the nonzero speed persists for parallel disks in the ambient parameter chart by the implicit function theorem. The slicing argument there gives dimension $`2m`$ in the prescribed neighborhood. This proves part 1, in particular dimension two on every one-parameter dissipative family at each of its own bifurcations.

## 2. A directional estimate for power series

We give the elementary polynomial estimate used below. In $`\mathbb C^k`$ with $`k\ge1`$, let $`E`$ be bounded with Hausdorff dimension greater than $`2k-2`$. For every closed ball $`K`$ centered at zero and containing $`E`$ in its interior, there exists $`C`$ such that

```math
\sup_K |P|\le C^l\sup_E |P|,\quad \deg P\le l,\quad l\ge1 .
\tag{1}
```

This is a form of the Bernstein–Walsh estimate. Here is a proof including the dimension threshold. By scaling let $`K`$ be the unit ball. If (1) fails there are polynomials $`P_j`$ with degrees at most $`l_j\ge1`$, supremum one on $`K`$ and supremum at most $`\epsilon_j=\exp(-j^4 l_j)`$ on $`E`$. Set

```math
u_j=\frac{1}{2l_j}\log(|P_j|^2+\epsilon_j^2),\qquad
 \mu_j=\Delta u_j\ge0
```

with the real Laplacian. These smooth subharmonic functions have a common upper bound on the ball of radius eight. Indeed restriction to any complex radial line gives $`|P_j(z)|\le\max(1,|z|^{l_j})`$ by the exterior maximum principle. At a maximum point of $`|P_j|`$ on $`K`$ the value of $`u_j`$ is nonnegative. The ball submean inequality there, say at radius six, gives uniformly bounded $`L^1`$ norms on the ball of radius four. Applying the Laplacian to a compactly supported cutoff then bounds the masses of $`\mu_j`$ on the ball of radius three.

For $`x\in E`$, we have $`u_j(x)\le-j^4+1`$. Some spherical average about $`x`$ at radius between $`1/2`$ and $`1`$ is at least $`-C'`$ by the $`L^1`$ bound. Integrating the radial derivative of the spherical average by the divergence theorem gives, with $`N=2k`$,

```math
\int_0^1\frac{\mu_j(B(x,t))}{t^{N-1}}\,dt
 \ge c(j^4-1-C').
```

Consequently the finite measure $`\mu=\sum_j j^{-2}\mu_j`$ restricted to the ball of radius three has infinite such integral at every $`x\in E`$. For every $`s>N-2`$ this forces $`\limsup_{t\downarrow0}\mu(B(x,t))/t^s=\infty`$. For arbitrary $`A>0`$ cover $`E`$ with arbitrarily small balls satisfying $`\mu(B)>A\,\operatorname{rad}(B)^s`$. A disjoint subcollection with fivefold dilates covering $`E`$ gives $`s`$-dimensional Hausdorff measure at most $`10^s\mu(\mathbb C^k)/A`$. Letting $`A`$ tend to infinity proves the contradiction.

## 3. A common radius for central saddles

Assume $`m\ge2`$. We first bound by $`2m-4`$ the dimension of the directions along which the restricted family is weakly stable at $`o`$. Consider the dissipative case, and also a full component based at $`|J(o)|=1`$. In the latter case discard first the directions annihilated by $`dJ_o`$, a projective hyperplane since $`J`$ is a submersion.

Suppose that the remaining stable directions have larger dimension. In an affine chart write them as $`(1,w)`$ with $`w\in\mathbb C^{m-1}`$. By countable stability of dimension we can take a bounded subset $`E`$ of dimension $`>2m-4`$ with a common parameter radius $`r>0`$ on which each line family is weakly stable on a neighborhood of the closed disk. All saddle points at $`o`$ then continue individually as saddles throughout each such disk and account for every saddle there, by simplicity and continuation on the disk in both directions.

We can also take a common bound on the coordinates of the saddle points over the circles $`|t|=r`$ on those lines. In composition charts this follows from the filtration. For a general dissipative family let $`Z`$ be the local proper analytic exceptional set for [DL, Proposition 1.1]. Directions along which the line germ is contained in $`Z`$ lie in the zero set of a nonzero leading homogeneous term of a local defining function, hence have dimension at most $`2m-4`$. Every remaining line avoids $`Z`$ on some sufficiently small closed circle. We may group directions by a choice of rational radius as above and by a positive lower bound $`1/j`$ on the distance of this circle from $`Z`$, keeping the parameter disks in a fixed compact subball. On the resulting compact set away from $`Z`$ a finite cover by composition charts gives the uniform bound, after conjugating back. One of these countably many choices still gives the required dimension of $`E`$.

For each central saddle take its local holomorphic periodic point germ and its two multiplier germs for the period. Use the stable multiplier and the **reciprocal** unstable multiplier, composing each with a unit disk automorphism taking its central value to zero. The two resulting germs are bounded by one on the line disks. This normalization is essential when some central multipliers approach the unit circle.

In the Taylor series of each scalar germ, let $`A_l`$ denote its homogeneous part of degree $`l`$. Cauchy's estimate on these lines gives

```math
|A_l(1,w)|\le M r^{-l}\quad(w\in E),
```

with $`M`$ independent of the saddle and $`l`$. Apply (1) with $`k=m-1`$ on a ball also containing the unit polydisk. Each coefficient of $`A_l`$ is bounded by $`M(C/r)^l`$ by the polydisk Cauchy estimate, since the exponent of the first variable is recovered from the total degree. The number of terms grows only polynomially with $`l`$. Thus all germs extend on one common small ball. The two normalized multiplier series have modulus less than $`1/2`$ there after shrinking once more, uniformly for every saddle, since their constant terms vanish.

Undo the disk automorphisms. The periodic point equations, the characteristic equation for the stable multiplier and the reversed characteristic equation for the reciprocal unstable multiplier continue as identities. The reciprocal cannot vanish since the reversed polynomial has constant term one. Hence every central saddle stays a saddle and different branches for the same iterate cannot merge by simplicity.

For clarity we rule out extra saddles appearing away from the center. In the dissipative case choose a regular point of one of the selected disks inside the common ball, off $`Z`$. There all saddles are accounted for by the continued central points. On a composition chart about that point their graphs lie in the bounded-orbit sets and at that point are dense in $`J^*`$. [DL, Proposition 3.14](https://arxiv.org/pdf/1305.2898) gives weak stability on the chart, so the same accounting holds throughout it by constancy of the counts at each iterate. Propagate over overlapping charts along paths in the ball minus $`Z`$, which is connected. The removable-set argument of [PC-13466, Section 8](https://github.com/QingyunQian/OpenProblemHunter/blob/169f90414fd057cbe210dc7a1c2b049b60ae3663/problems/PC-013466-solution/proof.md) now gives weak stability across $`Z`$. This contradicts the choice of $`o`$.

In a full component at $`|J(o)|=1`$ take a smaller product neighborhood in coordinates including $`J`$. Each side of $`|J|=1`$ is connected and a selected line meets both sides by the nonvanishing derivative. Apply the same propagation on each side, using the inverse on the expanding-volume side. This gives stability off $`|J|=1`$ throughout a neighborhood. Section 1 of the main proof puts bifurcations off that hypersurface in every neighborhood of $`o`$, again a contradiction.

This proves the bound on stable directions. In the strictly dissipative or expanding-volume case every other direction has a bifurcation at the center in the restricted family. Part 1 in dimension one gives part 2.

## 4. Lines through a conservative parameter in the full family

For part 3 we still have to find bifurcations off $`|J|=1`$ **on the line itself**. Use a countable dense set of values $`J_*`$ on a small arc of the unit circle about $`J(o)`$, excluding $`J(o)`$. In each complex fiber $`J=J_*`$ the set of parameters having any periodic multiplier of modulus one has Hausdorff dimension at most $`2m-3`$.

Here is the dimension check. For each period test $`n`$, Section 1 of the main proof gives a holomorphic determinant $`D_n(\lambda,\xi)`$ detecting multiplier $`\xi`$. On that fiber for each fixed $`\xi`$ of modulus one it is not identically zero. At a zero there is a derivative in fiber coordinates of some order that does not vanish. Take the least such order, which is positive. A derivative of one lower order vanishes there with nonzero fiber gradient. Its zero set, allowing $`\xi`$ to vary on the circle, is locally a smooth real manifold of dimension $`2(m-1)+1-2=2m-3`$ by the implicit function theorem. These sets, over countably many derivatives and charts, cover all the required pairs. Projection and a countable union over periods give the claim.

Project these exceptional sets from $`o`$ to directions in the chosen chart. The projections are locally Lipschitz away from $`o`$, so the union still has dimension at most $`2m-3`$. Discard it, the stable directions of Section 3, and the directions annihilated by $`dJ_o`$. On any remaining line use $`J`$ as a holomorphic coordinate near $`o`$. The points on the unit arc with no periodic multiplier of modulus one are dense there by construction.

Suppose the restricted family is stable at every point off this arc in some disk about $`o`$. Fix a period test $`n`$. Points on the arc with a unit multiplier for this test are locally isolated. Indeed near any point of the arc use a holomorphic coordinate real on the arc. The finitely many roots of the monic characteristic determinant in $`\xi`$ are holomorphic after a finite power substitution in this coordinate centered at the point. One can first remove repetitions over the field of meromorphic germs, then use the nonzero discriminant of the reduced polynomial on a punctured disk, finite monodromy and boundedness of the roots. On a chosen lift of each of the two real sides along a ray, each squared modulus minus one is real analytic up to the origin. Identical vanishing is precluded by the dense set established above. This proves local isolation.

It follows that the saddle counts for this iterate are locally constant off a discrete subset of the disk. They extend across each such point by the finite-cover argument in Section 8 of PC-13466. In detail, periodic points stay locally bounded, and after a finite power substitution the saddle branches extend. The contracting multiplier and reciprocal expanding multiplier stay strictly in the disk by the maximum principle. Hence branches remain simple, and every saddle at the center of the substitution already persists. This applies separately to all $`n`$ on the same disk, giving weak stability there. This contradicts the choice of direction.

Consequently the restricted family has bifurcations off the arc in every neighborhood of $`o`$. Applying part 1 on small disks about them, using inversion when necessary, proves part 3.

## Dependence on earlier results

The proof uses the continuation estimates for PC-13466, Dujardin's reduction from a nonpersistent contact to a quadratic unfolding, and Sections 2–5 of the main proof. It uses neither an open-set theorem for instability nor an identification of the restricted bifurcation locus with the intersection of the ambient locus and the line.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
