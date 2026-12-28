# A second proof by inverse islands and exact orbit portraits

Put $`F_j=f_\lambda^j(c)`$, $`T=T_c`$, $`n=m+p`$, $`p\ge1`$. Write $`D_{m,p}`$ for the full equation divisor $`F_{m+p}=F_m`$. We give a proof of PC-15000 independent of the boundary lemma and the recent dynamical regularization preprint. It also yields the following refinements.

* When $`m,p\to\infty`$ at **arbitrary relative rates**, the sum of the multiplicity-one components of $`D_{m,p}`$, divided by $`d^{m+p}`$, tends to $`T`$. Restricting to exact preperiod $`m`$ and exact period $`p`$ gives $`(1-1/d)T`$. This latter limit holds with equation weights, reduced weights or just multiplicity-one components.
* If $`m\ge1`$ is fixed and $`p\to\infty`$, the exact-portrait part with equation weights divided by $`d^{m+p}`$ tends to $`(1-r/d)T`$, where $`r`$ is the generic local degree of $`f_\lambda`$ at $`F_{m-1}`$. For $`m=0`$ the coefficient is one.
* If $`p`$ is fixed and $`m\to\infty`$, let $`B_p`$ be the set for a generic map of the family of points $`y`$ of **exact** preperiod one and exact period $`p`$. Give $`y`$ its zero order $`b_y`$ in the equation $`f^{p+1}(y)=f(y)`$ in the single phase variable. With the same divisor weights and denominator $`d^{m+p}`$, the exact-portrait limit is

```math
d^{-p-1}\left(\sum_{y\in B_p} b_y\right)T.
\tag{1}
```

  The denominator here is chosen for comparison between the three regimes. For the full divisor with fixed $`p`$, the limit with this denominator is $`(1+(1-e)d^{-p})T`$.

Exactness and multiplicities refer to generic points of irreducible hypersurfaces. A multiple component of weight $`b>1`$ contributes $`b`$ to the weighted divisor, one to its reduction and zero to its multiplicity-one part. The words “generic map” for any finite set of orbit conditions exclude the proper analytic jumping loci in the family. Finite fibers and their local orders are locally constant as such data off these loci, by the reduced root equations and continuation. Monodromy can permute the roots.

## 1. Counting inverse islands on a disk

We give the covering argument, in the spirit of [Ahlfors' islands estimate, as explained by Eremenko, (5.4)](https://www.math.purdue.edu/~eremenko/dvi/ahl.pdf#page=18). Use spherical area $`\omega`$ of mass one. On a parameter disk put $`T_j=d^{-j}F_j^*\omega`$. We have $`T_j\to T`$, also with any smooth probability density in place of $`\omega`$, since the difference has a bounded smooth potential before pullback. The usual homogeneous lift potentials give

```math
T_j-T=dd^c O(d^{-j})
\tag{2}
```

locally, with a uniform bound on the indicated continuous potential. We use $`dd^c\log|z|=\delta_0`$.

Let $`V`$ be an inner open parameter disk with $`T(\partial V)=0`$ and boundary image length $`L_j=o(d^j)`$. Almost every radius works. On a compact interval of radii $`\int L_j^2\,dr=O(d^j)`$ by Cauchy–Schwarz and the area bound, so the squared normalized lengths are summable almost everywhere.

Take $`q\ge3`$ smooth Jordan domains $`U_i`$ on the sphere with pairwise disjoint closures. Let $`N_{ij}`$ count the components relatively compact in $`V`$ mapping biholomorphically to $`U_i`$ by $`F_j`$. With $`S=d^j T(V)`$ we have

```math
N_{ij}\le S+o(d^j),\qquad
 \sum_i (S-N_{ij})_+\le4S+o(d^j).
\tag{3}
```

The sum of degrees of **all** relatively compact components over any one $`U_i`$ is at most $`S+o(d^j)`$ by integrating a smooth probability density supported there. We may suppose $`T(V)>0`$, so the maps are eventually nonconstant.

Embed a finite connected piecewise smooth graph on the sphere with $`q`$ faces, each containing the closure of its assigned domain. For example surround the first $`q-1`$ domains by disjoint circles in the topological sense and join these by arcs forming a tree of connections away from the last domain. Subdivide at junctions. Average small rotations of this graph with smooth probability density on the rotation group, keeping the containment strict. For almost every rotation, no critical value is on the graph and the boundary crosses the graph transversely away from vertices. For each vertex the expected number of preimages in $`V`$ is $`S+o(d^j)`$ by the smooth density observation. The expected number of crossings on the boundary is $`O(L_j)`$. Indeed for uniform rotations the crossing integral of two rectifiable smooth arcs is bounded by a constant times the product of lengths, by the area formula. Equivalently count coincidences of points of the two arcs after rotation, integrating over the two arclengths and the remaining circle of rotations about a matched point. The Jacobian contains the absolute sine of the crossing angle, bounded by one. A bounded density changes only the constant.

In the pulled back graph the interior vertex degrees are the original degrees, and boundary cuts have degree one. Thus the expected number of edges minus vertices is

```math
(q-2)S+o(d^j),
```

by the sphere Euler formula and the bound on boundary cuts. A planar finite graph in the closed parameter disk has at least this difference many bounded complementary regions, by Euler's formula with its number of connected components. Here one can view the graph in the plane without adding the boundary of the disk. Each bounded region lies in the disk and maps properly onto a target face, since its entire frontier maps into the graph. This is true also if a frontier touches a boundary cut. Over the assigned $`U_i`$ the region therefore supplies at least one relatively compact component. This proves the lower bound $`(q-2)S+o(d^j)`$ on the total number of components, using the average over rotations. Their total excess degree over one is at most $`2S+o(d^j)`$, so discarding the nonunivalent ones proves (3).

On each remaining sheet write $`\lambda=\lambda(z)`$, $`z\in U_i`$. On fixed compact subdisks the oscillation of $`\lambda`$ is $`o(1)`$ except on $`o(d^j)`$ sheets, since the sum of their parameter areas is bounded. Moreover for any holomorphic sphere-valued maps $`a_j`$ with

```math
\int_V a_j^*\omega=o(d^j)
\tag{4}
```

we can simultaneously make the oscillation of $`a_j\circ\lambda`$ there $`o(1)`$. Indeed the summed areas are $`o(d^j)`$, so discard $`o(d^j)`$ sheets to make the individual areas tend uniformly to zero. Holomorphic maps to the sphere with area tending to zero have vanishing oscillation on interior compact connected sets. To see this on a disk, a surrounding circle in a fixed annulus has image length tending to zero by the length-area estimate. Outside a small ball containing that circle image, the number of inverse images in the disk it bounds is constant and must be zero by the area bound. Use finitely many such disks. This proof works on any fixed compact subdisk of a Jordan domain.

## 2. Freezing the last steps

We work near generic parameters, excluding maps with extra exceptional points. If $`e=1`$ use local polynomial coordinates as in Section 1 of the [first proof](proof.md). All iterates of the mark avoid infinity in these coordinates. A moving Möbius change does not change $`T`$. On the sphere write $`\mu_f`$ for the probability obtained from the escape potential of a homogeneous lift. In particular $`\mu_f`$ is nonatomic, varies weakly continuously with $`f`$ and equals the weak limit of $`d^{-k}(f^k)^*\omega`$. These facts follow from continuous local potentials and the uniform telescoping estimate.

Locally uniformly in such maps, we have

```math
d^{-k}(f^k)^*\delta_a\longrightarrow\mu_f
 \quad(k\to\infty)
\tag{5}
```

for **all** targets when $`e=0`$, and for targets in any fixed bounded affine set in polynomial coordinates when $`e=1`$. It will suffice to take $`k`$ a multiple of three. Here and below uniform weak convergence is tested on each continuous function.

For a proof, every relevant local degree of $`f^3`$ is at most $`b=d^3-1`$. Three consecutive steps of local degree $`d`$ would repeat one of the at most two totally ramified points, giving an exceptional cycle. In the polynomial case take all relevant preimages inside a common larger escape radius. Every connected inverse image component of a sufficiently small spherical ball of radius $`s`$ under $`f^3`$ then has diameter at most $`C s^{1/b}`$, uniformly on a compact family as above. Indeed at a limiting fiber isolate the roots in disjoint coordinate disks, and for nearby maps and centers use the factorization into the roots in each disk times a unit bounded away from zero on a smaller disk. The sublevel lies in the union of at most $`b`$ balls of radius $`O(s^{1/b})`$ about those roots. Compactness gives the uniform assertion. In the polynomial case choose the radius strictly beyond the target bound with strict escape, so all successive small neighborhoods needed for pullback stay bounded.

If (5) fails, take a converging subsequence of the maps and use the potentials

```math
d^{-k}\log[f^k(z),a]\le0
```

with chordal distance. After adding the locally uniformly converging smooth-area pullback potentials these are subharmonic. Failure of local $`L^1`$ convergence of the displayed functions to zero would give, by subharmonic compactness and the upper limit estimate, a fixed open disk mapped into a ball of radius $`\exp(-\epsilon d^k)`$ along a subsequence. Pull back that ball in blocks of three. The diameter bound iterated $`k/3`$ times still tends to zero since $`b<d^3`$, an impossibility. This proves (5) for multiples of three, and the other two cases follow by first pulling the point back one or two steps and averaging. The same block bound shows that the largest weight of one root in (5) tends uniformly to zero.

Now let $`j\to\infty`$ and fix a large $`k`$. On a univalent island of $`F_j`$ the equation

```math
F_{j+k}(\lambda)=a_j(\lambda)
```

becomes

```math
f_{\lambda(z)}^k(z)=a_j(\lambda(z)).
\tag{6}
```

Assume (4), and in the polynomial case take the domains $`U_i`$ bounded and assume a uniform target bound on the interior subdisks used in (6). We will apply this to a fixed finite section locally, or to $`a_j=F_m`$ with $`m\le j`$ and $`j-m\to\infty`$. The latter satisfies (4) by (2), and boundedness at time $`j`$ forces boundedness at time $`m`$ by the escape radius.

Here are details of the lower estimate. Fix an arbitrarily small $`\eta>0`$. At any generic base parameter choose disjoint $`U_i`$ and interior continuous cutoffs $`0\le\phi_i\le1`$ of compact support in $`U_i`$ with

```math
\mu_f(\phi_i)<\eta,\qquad \sum_i\mu_f(\phi_i)>1-\eta.
```

Use the nonatomic measure, a fine grid with null boundaries and slightly shrunken, smoothed cells, dropping a small neighborhood of infinity if necessary. The strict inequalities persist on a small closed parameter neighborhood. The supports lie in compact subdisks of the respective $`U_i`$, with room to spare. Take $`V`$ there as in Section 1. By (5), for all sufficiently large fixed $`k`$, for every frozen parameter in this neighborhood and admissible target, the weighted root count in each support, divided by $`d^k`$, is at least

```math
w_i=\max(0,\mu_{f_*}(\phi_i)-2\eta/q),
```

where $`f_*`$ is the map at the base parameter and we shrink the neighborhood so each integral changes by less than $`\eta/q`$. The target bound for $`F_m`$ can be chosen in advance once the domains have been fixed.

On all but $`o(d^j)`$ univalent islands we still get at least $`d^k w_i`$ roots of (6) over $`U_i`$ with multiplicity. Otherwise pass to a subsequence with the parameter and target converging to constants on the chosen compact subdisk, including a neighborhood of the support. The roots of the limiting equation in the support persist with their total multiplicity in disjoint small disks, by the argument principle in local sphere charts. This also proves the assertion with **simple** roots when the frozen pairs stay in a compact set avoiding critical values of $`f^k`$. No lower estimate on the separation of roots as $`k\to\infty`$ is required.

Sum over the disjoint sheets and use (3). With denominator $`d^{j+k}`$, the lower limit of the mass in $`V`$ is at least

```math
T(V)\big(\sum_i w_i-4\max_i w_i\big)\ \ge\ (1-7\eta)T(V).
\tag{7}
```

For a fixed $`k`$, use continuity disks of any candidate limit or work on a closed disk inside the desired open set. More explicitly, the lower estimate for all these disks implies the same estimate on open sets by a finite disjoint selection inside the open set covering all but arbitrarily small $`T`$-mass, using the Vitali covering theorem for balls. Different parameter neighborhoods can use different fixed $`k`$, always with $`j`$ the final time minus $`k`$. The excluded analytic sets have zero $`T`$-mass. Sending $`\eta`$ to zero gives the lower bound $`T`$.

## 3. Full mass and logarithmic convergence

First suppose $`p\to\infty`$. Take $`j=m+p-k`$, $`a_j=F_m`$, so (7) gives the full lower bound. If $`p`$ is fixed instead, work at generic parameters where the distinct solutions of $`f^p(z)=z`$ are holomorphic sections with fixed multiplicities. Their multiplicities sum to $`d^p+1`$ on the sphere, or $`d^p`$ for the finite sections of a polynomial. On these charts the return equation factors into the equations $`F_m=a`$ for these sections with those weights. Apply (7) to each fixed section at final time $`m`$, giving the lower bound $`T`$ with the normalization of PC-15000 in this case too. In polynomial coordinates we can use $`d^{m+p}`$ throughout since the factor changing it to $`d^{m+p}+1`$ tends to one.

To pass from lower bounds to equality on a disk with $`T\ne0`$, take

```math
h=\begin{cases}
 \log[F_{m+p},F_m]/(d^{m+p}+d^m),&e=0,\\
 d^{-m-p}(\log|F_{m+p}-F_m|-\log^+|F_{m+p}|),&e=1 .
 \end{cases}
\tag{8}
```

As in the first proof, $`h\le o(1)`$ locally uniformly and adding continuous potentials tending locally uniformly to a potential of $`T`$ gives subharmonic potentials of the normalized divisors. In the polynomial case use local polynomial coordinates. For the separate statement about a fixed generically nonexceptional target section $`a`$ use $`d^{-j-k}\log[F_{j+k},a]`$ and the corresponding smooth-area potentials. The latter formula for a fixed section works in both cases.

A negative upper limit on an open set in the sense $`h<-\epsilon`$ uniformly along a subsequence is impossible if that set meets the support of $`T`$. Indeed it forces the two spherical images to be uniformly close there, also in the polynomial case by (8). On an inner compact set the area forms pulled back by two such maps $`A,B`$ differ by the exterior derivative of a one-form bounded by $`C(|DA|+|DB|)`$, using the short-geodesic homotopy and integration of the sphere area form along the homotopy. Against a compactly supported test the difference divided by $`d^{m+p}`$ tends to zero by Cauchy–Schwarz and (2). Yet the two normalized area limits differ by $`(1-\lim d^{-p})T`$, which is nonzero there. For the fixed target the second normalized area tends to zero.

This excludes collapse to minus infinity and forces every subsequential $`L^1_{\rm loc}`$ limit of $`h`$ to be zero on the support of $`T`$, using its upper semicontinuous representative and the subharmonic upper limit estimate after adding back the potentials. By (7) such a limit has nonnegative Laplacian everywhere. It is nonpositive and reaches zero in the interior, hence is identically zero. The argument is local near activity. Convergence then propagates through overlapping disks, since on a passive disk overlapping a region of convergence, collapse is impossible and the subharmonic nonpositive limit is zero on the overlap. In particular in changing polynomial coordinates the two affine descriptions differ by a parameter-dependent affine change, affecting the scaled log difference and scaled log maximum by $`O(d^{-m-p})`$ on compact sets. This gives convergence for both full return equations and fixed nonexceptional target sections on active disks. On an entirely passive disk for PC-15000 use only the passive argument in Section 2 of the [first proof](proof.md), which needs no boundary lemma.

## 4. Avoiding critical values when both times grow

Suppose $`m,p\to\infty`$, $`k`$ fixed and $`j=m+p-k`$. On the parameter disk we have weak convergence, locally in the parameter, of the measures

```math
(\mathrm{id},F_m)_* T_j\longrightarrow T(d\lambda)\,\mu_{f_\lambda}(dz).
\tag{9}
```

Here is a proof which does not impose a ratio between $`m`$ and $`p`$. The normalized graph currents $`d^{-m}[\operatorname{graph}F_m]`$ converge to the integral of the vertical fibers against $`T`$. Indeed their masses are locally bounded by (2). Their evaluations on smooth horizontal area forms tend to zero, and so do the mixed terms by Cauchy–Schwarz. A closed limit with only the vertical area test remaining is constant in the fiber variable in the sense of distributions, by testing against derivatives of one-forms in the two fiber directions. Thus it integrates fibers, and (2) identifies the transverse measure by testing against a parameter function times $`\omega`$.

Wedge with the continuous-potential dynamical current on the product, locally $`dd^c G_\lambda(Z)`$ for a holomorphic lift $`Z`$ of the sphere coordinate and the homogeneous escape function $`G_\lambda`$. Its slice on each fiber is $`\mu_{f_\lambda}`$. On the graph its pullback is $`d^m T`$ by the functional equation. The operation is continuous here by moving $`dd^c`$ onto the test function and using continuity of the potential and local mass bounds. This proves (9) with $`T`$ in place of $`T_j`$. Against a smooth compactly supported test $`\Phi(\lambda,z)`$, changing back to $`T_j`$ costs at most

```math
C_\Phi d^{-j}(1+d^m)=o(1).
```

Indeed integrate (2) by parts against $`\Phi(\lambda,F_m(\lambda))`$. Its Laplacian has total variation $`O_\Phi(1+d^m)`$ by the chain rule, holomorphicity and the spherical area bound. This proves (9).

The closed critical-value locus for $`f_\lambda^k`$ has finite fibers, so the right side of (9) gives it zero mass. Work over a closed inner parameter disk with an open collar. For each $`U_i`$ fix a smaller open round disk within the compact subdisk used in (6). Each inverse sheet carries $`T_j`$-mass equal to the spherical area of this round disk times $`d^{-j}`$ over it. Choose the frozen pair by evaluation at one point of that round disk. On sheets retained after Section 1 the parameter and target oscillations on the chosen compact subdisk tend uniformly to zero. Consequently the fraction, on the scale $`d^j`$, of retained sheets whose frozen pair comes within distance $`\delta`$ of the critical-value locus tends to zero in the iterated limit $`j\to\infty`$ (upper limit), then $`\delta\downarrow0`$. Use (9) on the closed $`2\delta`$-tube, with the collar for compact support. For each fixed $`\delta`$ on the other sheets every limiting root counted in (6) is simple. Locally the number of perturbed roots with multiplicity is one around each such root, so it is a simple parameter zero because the sheet is univalent. Thus (7) holds for the simple part alone, taking $`\delta`$ to zero after fixing $`k`$. By Section 3 the remainder has vanishing normalized mass.

To require exact preperiod $`m`$, the earlier relation $`D_{m-1,p}`$ must be excluded. It is a subdivisor of $`D_{m,p}`$ by composition, and has asymptotic mass $`T/d`$ in the normalization $`d^{m+p}`$. Away from the negligible nonsimple part of $`D_{m,p}`$ subtracting this divisor deletes precisely those with earlier preperiod. Indeed the period of the eventual orbit divides $`p`$. To require minimal period $`p`$, the sum of masses of $`D_{m,l}`$ with $`l\mid p`$, $`l<p`$, on any fixed compact subset is

```math
O(p\,d^{m+p/2})=o(d^{m+p}).
```

The constant is uniform by the full theorem for arbitrary sequences, which also handles bounded $`m+l`$ by a finite enlargement. On the simple part this bounds all remaining loss. This proves the first refinement.

## 5. One time fixed

For **fixed** $`m`$ and $`p\to\infty`$, the target $`a=F_m`$ is a fixed holomorphic section which is generically nonexceptional. Indeed any exceptional point belongs to a totally invariant finite cycle as a set, and a persistent hit would force a persistent relation. The following tightness property is useful. On a parameter disk, if a selection of points of $`D_{m,p}`$ has cardinality $`o(d^{m+p})`$ on compact subsets, then its **weighted** mass divided by $`d^{m+p}`$ tends to zero locally.

To prove this, we may work near generic parameters since the full limit is $`T`$ and has no atoms. For fixed large $`k`$, factor the last $`k`$ steps into the distinct inverse targets $`y`$ of $`a`$ with local degrees $`b_y`$ over a small generic chart. This is a factorization of holomorphic equations into units and powers of differences with these sections. Write $`j=m+p-k`$. Each univalent island of $`F_j`$ over a small Jordan domain enclosing exactly one moving $`y`$, well inside, gives one simple zero of $`F_j=y`$ and hence a zero of weight exactly $`b_y`$ in the original equation. Indeed on the sheet $`z=y(\lambda(z))`$ has exactly one root by the argument principle, taking a circle enclosing all values of that branch and disjoint from the others in a local coordinate. Make the domains disjoint by shrinking the parameter chart. The number of targets is eventually at least three and $`\sum_y b_y=d^k`$. By (3) these zeros alone have lower limiting normalized mass on $`V`$ at least

```math
\left(1-4\max_y b_y/d^k\right)T(V).
\tag{10}
```

Here $`b_y/d^k`$ tends uniformly to zero at generic parameters by the block argument of Section 2. More precisely for any prescribed loss take a sufficiently large fixed $`k`$ using the generic degrees (choose any one map avoiding the countable union of jumps), avoid the discrete jumping loci for that $`k`$, and cover by the corresponding small charts. Each counted weight is at most $`d^k`$, so removal of the selected points does not affect this lower bound. Disjoint disk selection and full mass convergence prove tightness. Equivalently the mass in components of arbitrarily large multiplicity has vanishing upper limit as the cutoff grows. This proof applies also to any fixed generically nonexceptional target on an active disk.

For $`m\ge1`$, on a chart where the local degree of $`f`$ at $`F_{m-1}`$ equals the generic value $`r`$, factor the last step. At an earlier relation the order in $`D_{m,p}`$ equals **exactly** $`r`$ times that in $`D_{m-1,p}`$, since the Taylor expansion at the moving point starts with a nonzero term of order $`r`$. Any jumping locus costs asymptotically zero by full convergence. Removing the earlier relations therefore costs $`rT/d`$. The shorter periods have reduced counts $`O(p d^{m+p/2})`$ on compacta as above, so their full weights are negligible by tightness. For $`m=0`$ only the latter removal is needed.

For **fixed** $`p`$, $`m\to\infty`$, use $`F_{m-1}`$ and factor $`f^{p+1}(z)=f(z)`$ on generic charts. A section contributes precisely to the selected portrait if it has preperiod one and exact period $`p`$. This is the set $`B_p`$ in (1). Every such section is nonexceptional. The fixed-target lower bound in Section 2 applies with factor $`b_y`$ to each section. On the sphere all sections together account for degree $`d^{p+1}+d`$, and the finite ones in polynomial coordinates for $`d^{p+1}`$. In each case this equals the total needed by Section 3 in the normalization relative to $`d^{m-1}`$. Thus the complementary sections also give their full lower bounds and there can be no excess. The excluded analytic loci carry no mass in the total limit. This proves (1).

## 6. Parameter manifolds and passive families

On a connected entirely passive family the full convergence follows from the local passive argument of the [first proof](proof.md). All selected subdivisors are dominated by the full one. On a family with activity the argument for the potentials in Section 3 works locally in higher dimension as follows. The short-geodesic estimate works against forms, using (2) for the trace masses on compact subsets. Thus there is no collapse on any ball meeting activity. On any convergent subsequence in local $`L^1`$, take another with summable errors on an exhaustion. For almost every parallel line in a fixed direction this gives local $`L^1`$ convergence there. The normalized divisors on those lines therefore converge distributionally. The current of the potential limit minus the reference potential has nonnegative directional second derivative on almost every line by the lower bound, which is automatic if the sliced activity vanishes. All generic hypotheses on the lines hold almost everywhere by Fubini applied to the countably many exceptional analytic sets. Integrate the directional inequalities on parallel lines and use a countable dense set of directions. The defect is plurisubharmonic, so the maximum principle proves it is zero, exactly as in Section 3. On overlapping passive balls, convergence to zero on an open subset excludes collapse and the same maximum principle applies. This also proves the fixed-target assertion on a connected active family.

For selected divisors, almost every parallel line meets hypersurfaces in their generic smooth parts transversely whenever it meets them at all. This follows from Sard's theorem on the smooth part under projection, avoiding lower dimensional exceptional sets, with countably many divisors. Thus exactness, reduction and simple weights on these lines agree with slicing. On the subsequence above the total sliced divisor converges to the sliced activity times the stated normalization constant. When this is zero it bounds all selected masses. Otherwise apply Sections 4–5 on the line. For a nonnegative test use Fatou's lemma for the selected part and its complement, together with convergence of the total mass against the test in the ambient chart. This gives convergence on directional tests. Polarization recovers the currents, and every subsequence gives the same limits.

## 7. Finite checks of the portrait conventions

[The accompanying program](exactreturn.py) checks 150 finite equations for $`z^d+t`$ marked at zero, with $`d=2,3,4,5`$. Run `python3 exactreturn.py` with python-flint. The [output](exactreturn.txt) includes the cases $`m=1`$, where $`r=d`$ and exact preperiod one is impossible. In degree two at $`(m,p)=(6,6)`$ the full equation has degree $`2048`$ and the exact part has $`864`$ distinct roots.

For clarity, the program divides the monic return polynomial by the earlier one for $`m>0`$, then by $`F_{\gcd(m-1,p)}^{d-1}`$. The latter removes the critical cycle overlap, since its zeros are parameters where the marked point is periodic with period dividing both $`m-1`$ and $`p`$. It divides out the already constructed exact factors for proper divisors of $`p`$. All divisions are checked in $`\mathbb Z[t]`$. For the remaining monic factor, coprimality with its derivative, every shorter-period equation and the earlier-preperiod equation is certified by reduction modulo $`1000000007`$. The removed factors have only excluded roots and every retained root is simple and has the intended portrait. These finite checks do not enter the analytic estimates.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
