# A localized criterion for bifurcation, with an alternative proof of the growth estimates

Use the hypotheses, notation and references of the [main proof](proof.md). A collision below means a tangency which is a limit of **transverse** intersections in the joint space of parameter and both intrinsic coordinates. Both coordinates at the collision must be finite. This excludes a multiple intersection that simply stays one multiple intersection in the local intersection family.

**Theorem.** Mark any two saddle points $`p,q`$ at a bifurcation parameter $`\lambda_*`$ and use their local continuations. They may coincide. In every neighborhood there are collisions of $`W^u(q)`$ with $`W^s(p)`$, lying on local complex analytic hypersurfaces of such collisions. One can avoid any prescribed proper analytic subset of the parameter neighborhood.

In a holomorphic family of compositions of fixed multidegree one can impose both of the following additional conditions at once.

* Constrain the stable coordinate to any fixed bounded open $`D`$ as in Section 1, with $`0\notin\bar D`$, escaping boundary, and a transverse homoclinic point of $`p`$ inside at $`\lambda_*`$. Such a window exists for every $`p`$ and can be taken arbitrarily near zero by forward returns.
* Require the modulus of the unstable coordinate to exceed any prescribed finite bound.

The two assertions also apply wherever there is a local holomorphic polynomial conjugacy to such a family, in the corresponding coordinates. In particular for $`p=q`$ one obtains actual bifurcating homoclinic contacts for the specified saddle. There is no assertion of simple quadratic contact or of a nonzero first parameter derivative in an arbitrary family.

## 1. Deterministic bounds on the lifted region

Here is an alternative to all the stochastic stopping estimates in the main proof. It applies to the same logarithm covering and uses only harmonic comparison. Work on the component containing $`P`$ cut out by the strict inequalities before (2) in the main proof. The closure is compact and $`w`$ is a local coordinate on a neighborhood of it, since the derivative is nonzero there. Take $`M`$ any upper bound for $`h`$ on this closure. Write

```math
a=\frac{h-B}{M-B},\qquad
 b=\frac{|\lambda-\lambda_0|^2+e^{-2B}(r^2-|w|^2)}{\delta^2}.
```

Thus $`a`$ is harmonic, $`0\le a\le 1`$, and $`b\ge0`$ is superharmonic by $`|d\lambda/dw|\le e^{-B}`$. On the parameter boundary $`b\ge1`$.

Let $`E`$ be the projection to $`|w|=r`$ of the portion of the closure there. It is compact. Take any continuous function on the circle, between zero and one, equal to one on $`E`$, and let $`u`$ be its Poisson extension. On the boundary of the component $`a\le u(w)+b`$, because $`a=0`$ at the height cutoff. By the maximum principle the inequality holds at $`P`$. Take the infimum over those functions. This gives

```math
\frac{H-B}{M-B}\le\frac{|E|}{2\pi r}
                   +\frac{r^2 e^{-2B}}{\delta^2},
\tag{A}
```

where $`|E|`$ is arclength. Nothing here assumes that $`w`$ separates different sheets, or that the lifted boundary is smooth. Formula (A) gives precisely the positive fractions of angles required in Sections 4 and 6.

For Section 5 take $`r=R`$. There is a disk $`|w-z|<\eta`$ excluded from the projection, with $`|z|\le R-1`$. We can decrease $`\eta`$ uniformly so that $`0<\eta<1`$. On the remaining closed region use the function

```math
u(w)=1-\frac{1}{L}\log\left|
             \frac{R^2-\bar z w}{R(w-z)}
          \right|,\qquad L=\log(2R/\eta).
```

The logarithm is the disk Green function with pole $`z`$, zero on the outer circle and between $`0`$ and $`L`$ off the excluded disk. Since $`w=0`$ is attained, $`|z|\ge\eta`$. The comparison now gives

```math
\frac{H-B}{M-B}
 \le 1-\frac{\log(R/(R-1))}{L}
             +\frac{R^2 e^{-2B}}{\delta^2}.
\tag{B}
```

The middle decrement is a fixed strictly positive number. Using it for $`\beta`$ in both stages gives (9) of the main proof. This establishes every bound needed from stopping by maximum principles alone.

## 2. Only transverse sheets in one window are needed

Take a common return iterate $`F`$ for the two marked saddles. Use $`U`$ for the unstable parametrization of $`q`$ with multiplier $`a`$ and $`V`$ for the stable parametrization of $`p`$ with multiplier $`b`$. We now use $`a,b`$ for the multipliers only. The argument below is local on a parameter ball where $`\partial D`$ stays in backward escape and there is a transverse homoclinic point of $`p`$ in $`V(D)`$.

Assume that there are no collisions of this pair with $`v\in D`$ anywhere on that ball. Consider only the transverse points of

```math
U_\lambda(u)=V_\lambda(v),\qquad v\in D .
```

They form a manifold locally biholomorphic over the parameter space. They are closed among all incidences in this window by the no-collision assumption. Over compact parameter subsets their $`v`$ coordinates stay in a compact subset of $`D`$ since $`U_\lambda(\mathbb C)\subset K_\lambda^-`$. In particular bounded parts in $`u`$ are compact. Zero is excluded uniformly as an unstable coordinate there. Indeed $`U_\lambda(0)=q_\lambda`$ cannot be in the stable manifold of $`p_\lambda`$ for the common return unless $`q_\lambda=p_\lambda`$, and then its stable coordinate would be zero.

These facts suffice for the proof of the logarithmic derivative bound (1) on the transverse sheets. For clarity the roles of the two saddles in that argument are as follows.

1. The potential in the distance estimate (5) uses the truncated stable manifold of $`p`$. Its pullback at unstable coordinate zero is bounded below by the separation from $`q`$ just proved. The finite order and the excluded escaping disk are obtained from $`U`$ and the expanding multiplier at $`q`$.
2. At a hit the entire orbit is bounded. The comparison up to time $`k`$ uses the initial unstable disk of $`q`$. Subsequent times use $`V(b^l v)`$ near $`p`$. The later part is separated from $`V(D')`$ exactly as before. Nothing requires the initial and final saddles to agree.
3. Every maximization is now on the transverse incidence only, compact under the specified bounds. Sections 4–6 with (A) and (B) give (1), and Gronwall and monodromy give holomorphic continuations over a common smaller ball. Persistent nontransverse sheets that are disjoint from the transverse closure play no role.

We explain why there are enough intersections for the stability implication. We use the transverse connections of any two saddles in both directions, as in [Dujardin, proof of Lemma 5.8](https://arxiv.org/pdf/2306.08160). This also follows from the argument of [Dujardin and Lyubich, Lemma 4.1](https://arxiv.org/pdf/1305.2898) by using the unstable disk of one saddle and the stable disk of the other in the two halves of the Pesin-box construction, for the common iterate.

At the center, disks of $`W^u(q)`$ approximate any given compact local disk of $`W^u(p)`$ in $`C^1`$ by the inclination lemma at a transverse connection. Thus some transverse intersection of $`W^u(q)`$ with $`V(D)`$ exists. For $`p=q`$ the given homoclinic point suffices. At this hit a small disk in $`V(D)`$ crosses $`W^u(q)`$ transversely. Its backward return iterates approximate local stable disks of $`q`$, first at $`q`$ and then anywhere on $`W^s(q)`$ by further fixed iterates. Intersecting with $`W^u(q)`$ shows that iterates of transverse hits in the window approximate every transverse homoclinic point of $`q`$. Conversely each transverse hit belongs to $`J^*`$ by approximating the stable disk of $`p`$ with stable disks of $`q`$ from the other connection and using the transverse homoclinic characterization of $`J^*`$. These arguments use local subdisks, so global properness of the immersions is unnecessary.

The continued graphs and their iterates are contained in $`K_\lambda`$ and dense in $`J^*`$ at the center. [DL, Proposition 3.14](https://arxiv.org/pdf/1305.2898) gives weak stability. We have proved the implication on any such ball. In the absence of collisions in the window, the center is stable. The same proof applies at every point of the ball. In particular, allowing persistent tangencies elsewhere cannot account for a failure of stability.

## 3. The local analytic sets and escape of the unstable coordinates

First there is no common curve germ of the two manifolds in this window at a fixed parameter. Otherwise the incidence over the $`u`$-plane has a positive-dimensional component. Projection to $`u`$ is proper by compactness of the possible $`v`$ coordinates on bounded $`u`$ sets, and one-to-one by injectivity of $`V`$. Locally a common curve germ projects onto a neighborhood by immersion. At any finite limit of such germs the local graph equation vanishes identically by accumulation of zeros, so the projection of the common-germ locus is also closed. It would cover the plane, making the nonconstant entire map $`U`$ bounded by the compact $`V(\bar D)`$. This is impossible. Hence there are finitely many hits in every bounded closed range of unstable coordinates.

At a tangency use a phase-space projection nonsingular on both local branches to write them as graphs. Weierstrass preparation of their difference gives a monic polynomial $`P`$ in the common graph coordinate over the parameter germs. Isolate this intersection so all roots over the center coincide. Write

```math
P=\prod_{i=1}^m P_i^{e_i}
```

with distinct monic irreducible factors, using unique factorization of convergent power series and Weierstrass preparation. The discriminant of the reduced product is not identically zero by characteristic zero. Outside its zero set only the factors of exponent one can give transverse hits. In fact every transverse hit belongs to such a factor. Conversely, any root of an exponent-one factor is approximable by transverse hits by continuity of roots from outside that zero set.

Consequently local collisions are given by the following union of zero sets.

* Include the discriminant of each exponent-one factor of degree at least two.
* Include the resultant of each exponent-one factor with every other distinct factor.

The entries are nonzero holomorphic germs. Every parameter in the indicated zero sets has a multiple root approached by simple roots in the isolated patch. Thus a collision lies on a local analytic hypersurface of collisions, and all collisions in the patch project into a proper analytic set. This formulation takes account of the possibility that the discriminant of $`P`$ itself vanishes identically.

Fix any bound $`L_0`$. In the central fiber there are finitely many intersections with $`|u|\le L_0`$ and $`v\in D`$. Simple ones have neighborhoods with no collision. The other ones have the patches just analyzed. By compactness, after shrinking the ball, all collisions in this bounded range occur in those finitely many patches. Their projections thus lie in a proper analytic subset. Enlarge that subset by any other prescribed proper analytic subset.

If all collisions in the window were confined to the enlarged subset, the preceding stability implication would give weak stability on its complement. Section 8 of the main proof extends stability across a proper analytic subset using the fixed-point counts at each period. This contradicts bifurcation at the center. There is therefore a collision outside the enlarged subset, necessarily with $`|u|>L_0`$, in every sufficiently small ball. Its patch can be taken to preserve the strict coordinate conditions. This proves the localized assertion.

## 4. Arbitrary parameter families

Take the two saddle continuations on a ball about the bifurcation parameter. Off a proper analytic set one has local polynomial conjugacy to holomorphic compositions of fixed multidegree by [DL, Proposition 1.1]. Add the prescribed exceptional analytic set to it. There must be a bifurcation parameter off this union in every small ball by the same removability argument. At that parameter take a local composition chart and choose a stable window for the continued $`p`$. The localized theorem gives collisions and their hypersurfaces inside the chart. The local conjugacy preserves incidence, tangency and the convergence of nearby transverse intersections, so these give the required parameters in the original family.

The conclusion about large intrinsic coordinates in a fixed window was stated in composition charts. The last argument needs no common escape filtration across a change of normal form.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
