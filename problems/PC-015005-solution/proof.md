# Laminarity and the failure of uniform laminarity modulo an analytic set

Let $`r=D-k`$. The two conclusions in the question have different answers.

* The measured-disk conclusion holds. Part I proves it for both moduli spaces.
* The proposed exceptional-set conclusion is false. Part II gives a counterexample for quartics and $`k=2`$, in an open set where one finite critical point escapes. In particular the conjecture **as stated** has a negative answer. Part II is independent of Part I.

The distinction is that a representation may discard a null family of disks, while in a uniform lamination even limits through points of the support must be compatible.

The [supplement](patches.md) strengthens Part II. It works in every polynomial degree at least four and shows that entire relatively open patches of the parabolic hypersurfaces fail the uniformity condition.

## Part I. The measured-disk conclusion

### 1. Two inputs and a local setup

We use Dujardin's [survey](https://arxiv.org/pdf/1111.3989), especially Section 3, and [The supports of higher bifurcation currents](https://arxiv.org/pdf/1202.3249), especially Section 4. Work locally where the critical points are simple, marked, and the moduli chart is nonsingular without stabilizers. The deleted proper analytic loci are null for the trace measure of $`T_{\rm bif}^k`$ by the continuous potentials and the Bedford–Taylor noncharging property. This also allows passing between such charts and finite markings. By shrinking, fix $`r`$ criticals in attracting basins. Label the others $`c_1,\ldots,c_k`$. Up to a positive constant the current here is

```math
T_1\wedge\cdots\wedge T_k ,
```

where $`T_i`$ is the activity current of $`c_i`$. Indeed the bifurcation current is the sum of the individual currents up to normalization, passive criticals contribute zero, and each individual current has square zero.

We use the following two facts.

1. Near any support point the product is a weak limit of positive averages of integration over the proper intersections

```math
f_\lambda^N(c_i(\lambda))=h_\lambda(x_i),\quad 1\le i\le k. \tag{1}
```

Here $`h`$ is the dynamical holomorphic motion of a compact expanding set for an iterate, with the $`x_i`$ chosen there. This is the approximation in Dujardin's supports paper, Section 4, equations (7)–(8) and the convergence preceding them. It uses the balanced measure with continuous potential on a two-branch repeller, with $`N`$ taken along multiples of its return time. The intersection chains are generically transverse for almost all target tuples. The targets lie in the Julia set.
2. At trace-almost every point the local dimension of holomorphic Julia-stable deformations is at most $`r`$ (survey, Proposition 3.19). In particular the normalized quasiconformal deformation germ has dimension at most $`r`$ there. We use [Astorg, Theorems 4.3 and 4.5 and Corollary 8](https://arxiv.org/pdf/1406.1464). The map from the open ball of invariant Beltrami coefficients to maps by normalized conjugacy has constant rank, invariant under quasiconformal conjugacy, and its local image at zero is a complex submanifold germ. Work off the proper fixed-point discriminant and use three fixed points, including infinity in the polynomial case. Their continuations are simple there. This is a slice for Möbius conjugacy. In the polynomial case a conjugacy fixing the distinguished totally invariant infinity preserves the polynomial locus, and the two other fixed points normalize affine conjugacy. Fixed-point simplicity is preserved here locally. Holomorphic disks from the deformation map are Julia-stable by the normalized holomorphic motion. Thus the rank bound follows from the stated dimension bound. We only use the germ from small coefficients, not a claim that the global deformation space is embedded.

In using fixed-point normalization we may delete all fixed-point collisions, a trace-null analytic locus. For polynomials of degree at least three there are at least two remaining finite fixed points. The polynomial problem has $`k<D`$.

We may also delete for measure purposes all critical orbit coincidences among the selected criticals, including preperiodicity, and multiplier zero for their finite attracting cycles. These are countably many proper analytic conditions. See Section 5 for nonpersistence.

For selected orbits in finite attracting basins the relevant exclusions hold on open charts about the remaining points. In an attracting basin with nonzero multiplier, iterate to a common small linearizing neighborhood at one cycle point, using an appropriate time for each critical. The resulting nonzero coordinates have disjoint orbits under multiplication by the multiplier, a locally open condition by discreteness. For escape use a Böttcher neighborhood. Here a distinction between the source and the target of an orbit relation matters. At a support point all escaping finite criticals are selected. In fact one further attracting critical would leave at most $`k-1`$ active ones in a neighborhood, forcing the wedge to vanish there. Thus a positive iterate of a selected escaping critical at the regular center cannot be a nonselected critical, since the latter would escape as well. It also avoids every selected critical by disjoint basins or the deleted coincidences. All sufficiently late images of the selected escaping criticals are uniformly in a forward invariant neighborhood of infinity missing all finite critical points. Avoidance for the remaining positive times persists on a neighborhood by a **finite** check.

This gives precisely the open condition used for the surgery in Section 3. It does not require control on the late images of nonselected criticals off the support. Nor does the surgery require disjoint infinite tails of different escaping orbits. For the subsequent global conjugacy construction we will work off the real height walls where the escape rates agree up to a power of $`d`$. These walls for a fixed pair are locally finite within the region of escape because the two rates are positive and locally bounded above and below there.

### 2. Uniform graphs in basin coordinates

We describe $`r`$ holomorphic functions $`s`$ of the map and deformations giving sections of $`s`$ through the solutions of (1). The construction is uniform for all such solutions in a sufficiently small chart. The sections preserve the equations whatever their iterate $`N`$.

For a finite attracting cycle with $`l`$ selected criticals in its basin, use the multiplier $`\lambda`$ and the $`l-1`$ ratios of the linearizing coordinates of the iterated critical points to that of the first. Here and below use a fixed choice of times and local branches of logarithms. These functions are holomorphic by the local Koenigs construction. On logarithmic coordinates the period lattice is generated by $`2\pi i`$ and $`\log\lambda`$. Use the real-linear map fixing $`2\pi i`$ and sending $`\log\lambda`$ to the prescribed new logarithm. Add small smooth functions periodic for the **source** lattice to prescribe the new relative positions at the $`l`$ marked points. This is possible with disjoint translated bumps since the points are distinct modulo the lattice. The resulting map has the required equivariance, is a quasiconformal homeomorphism close in derivative to the identity, and is holomorphic in the prescribed parameters at every point. The Beltrami coefficient varies holomorphically and has norm at most a uniform constant times the change of coordinates. Descend by the exponential and pull the coefficient back by the dynamics through the entire basin, using the return equivariance. After integration, the conjugacy in the linearizing chart differs from this model by a conformal change intertwining the two copies of the new linear contraction, hence by a scalar. The multiplier and ratios are exactly as prescribed.

For the polynomial basin of infinity use for each selected escaping critical $`c`$ the coordinate

```math
s_c=\log B_f(f^M(c)),
```

where $`B_f`$ is the normalized Böttcher coordinate, $`M`$ is fixed large on the chart, and the choices are local. Suppose first that the selected heights $`g_f(c)`$ are distinct modulo multiplication by powers of $`d`$. In the log Böttcher coordinate $`w`$ use

```math
w\longmapsto w+\chi(\Re w),\qquad \chi(dx)=d\chi(x)\quad(x>0).
```

Here $`\chi(x)/x`$ is a smooth complex-valued periodic function of $`\log_d x`$. Disjoint bumps on that circle prescribe all changes with uniformly small derivative on the half-plane. This map commutes with the power dynamics and respects the period $`2\pi i`$. Pull back the coefficient as above. After integration the conformal ambiguity of a Böttcher conjugacy is only a root of unity, fixed locally by continuity.

These constructions apply simultaneously on disjoint basins, with the coefficient zero elsewhere. At points of (1) all the nonselected criticals are in the Julia set, so the chosen basins have no further criticals there. The normalized measurable Riemann mapping theorem gives holomorphic sections in the new coordinates. In particular the prescribed coordinates are a submersion there. Conjugacies transport the repeller by its marked motion, by uniqueness of nearby hyperbolic continuation (or by agreement on its dense periodic points). They preserve (1). For parameters in a single section the conjugacy between their maps can be taken with Beltrami norm at most $`C|s-s'|`$ and fixing the three normalizing points. Indeed the coefficients on the original map satisfy a uniform Lipschitz bound in the target parameters by the construction or Cauchy estimates, and the composition formula gives the assertion. Uniformity requires only smaller charts with a fixed margin of separation of the marked positions on the tori or height circle and the multipliers away from zero and the unit circle. It does not require a uniform area estimate on any Julia set.

### 3. Removing coincident heights in measure

For completeness we show why the real conditions $`g_i=d^a g_j`$ between distinct selected escaping criticals, $`a\in\mathbb Z`$, have zero trace measure. One cannot just invoke noncharging of complex analytic sets here. Use the same coordinate functions $`s`$, replacing the preceding infinity deformation temporarily by a surgery.

Choose disjoint little disks about the selected escaping criticals, so all forward images of the closed disks from time 1 on miss every disk and eventually enter a common forward invariant Böttcher neighborhood. This follows by the finite check above and holds uniformly near a given map. In each disk replace $`f(z)`$ by $`f(z)+t_c b_c(z)`$, with $`b_c`$ smooth supported inside and 1 near the critical point, and $`t_c`$ a small complex number. Work in finite plane coordinates. The changed map $`F`$ is quasiregular, has the same branch points, and images from the disks still avoid them thereafter. Use on the disks the complex dilatation of $`F`$, pull it back to first entries by the original $`f`$, and use the standard structure elsewhere except for the simultaneous finite-basin deformations. This gives an invariant structure for $`F`$. Its coefficient is holomorphic in the parameters with uniformly small norm, since only the first entry matters and all earlier branches are fixed.

To see the uniformity in this argument, choose the forward invariant outer neighborhood first. Choose a common entrance time $`M`$ into its interior and a positive separation from the finite critical set at each intermediate time, on a relatively compact smaller chart. Shrink the initial disks and then bound all $`|t_c|`$ by a common small constant. Continuity of the finitely many iterates ensures that every changed first image avoids the disks until it enters the outer neighborhood. Thereafter return is impossible. On each transition annulus $`|f'|`$ is bounded away from zero, so the dilatation of the modification is bounded by $`C|t_c|`$. At a point entering a disk the pullback along the earlier unchanged orbit multiplies the disk coefficient by a phase independent of the $`t_c`$. Earlier critical preimages may be ignored as a null set. The points that never enter and the components used for the finite attracting deformations have parameter-independent definitions for the original map. These observations justify both invariance and holomorphic dependence of the prescribed coefficient in the surgery parameters.

Straightening gives a holomorphic family of polynomials. In detail the normalized integrating maps $`h`$ depend holomorphically on the parameters at fixed points, and one can interpolate the straightened polynomial from $`d+1`$ distinct values $`h(f(z_j))`$ at $`h(z_j)`$ with fixed $`z_j`$ outside the surgery disks. Near infinity $`h`$ is conformal so the normalized Böttcher coordinates correspond. Consequently $`s_c`$ changes to

```math
\log B_f(f^{M-1}(f(c)+t_c)).
```

For clarity, the derivative of the displayed function of $`t_c`$ at zero is

```math
\frac{B_f'(f^M(c))}{B_f(f^M(c))}\,(f^{M-1})'(f(c)).
```

The first factor is nonzero by conformality in the outer neighborhood. No factor of the second vanishes by the preceding finite check. These derivatives are uniformly bounded away from zero after shrinking, and cross derivatives with respect to other $`t`$ coordinates vanish. The modulus and argument in the chosen local Böttcher chart are both free to vary. The finite attracting basins and their marked orbits do not see the modified disks, so the finite-basin coordinates still have the prescribed values.

These independent variables and the finite-basin variables therefore give sections of uniformly positive size by the inverse function theorem. The repeller and the critical orbits of (1) avoid the modified disks, and the straightening still transports those equations to the corresponding motions. These sections need not consist of global conjugates. They will only be used for the measure-zero assertion.

### 4. Passage to disks

Here are details for both versions of the graph argument. Near a regular support point take coordinates $`(s,x)`$ with $`s\in\mathbb C^r`$. The submersion at the center follows either by the same constructions there or by their uniform right inverses on the dense approximating points. By shrinking around the center, every regular intersection point of (1) in a small box $`W`$ through which the above construction is made lies on a graph over one common larger $`s`$-polydisk. These graphs lie in a relatively compact coordinate chart and satisfy (1) throughout. Indeed the deformations have uniformly positive parameter radius and are uniformly close to their centers for small changes, by normalized quasiconformal compactness. Use a smaller concentric base polydisk with closure still containing the projection of $`W`$ in its interior.

The intersection chains restricted to $`W`$ are sums of these full graphs restricted to $`W`$, counted once per distinct graph in the transverse case. At a regular point the graph fills the intersection germ by dimension. Two graphs agreeing on a germ agree throughout the base, and two distinct graphs meet only in lower dimension. There are only finitely many needed for any one proper cycle, by the common positive projected volume and local mass in the larger chart. For passage to the limit one can first approximate the averages in (1) by finite positive sums of the generic cycles, by approximating their integrals on a growing finite list of test forms including a positive mass bound on the enlarged graph region. Thus no measurable choice of graph extensions is required. The graph weights have bounded total mass by this same projection bound. Montel compactness on a slightly smaller base and weak compactness of finite measures yield a representation of the current on $`W`$ by a finite measure on graphs. Integration against smooth forms compactly supported in $`W`$ passes to this limit by local convergence of the graphs with all first derivatives.

In the surgery version each real height wall is a real affine equation in the $`s`$ variables since $`g_c=d^{-M}\Re s_c`$. It has zero volume on each graph. This proves the required trace-null assertion. We can therefore work in open charts of separated heights, using the global conjugacy version. Every limiting graph then consists of quasiconformally conjugate maps, with conjugacies of norm of complex dilatation $`\le C|s-s'|`$, by compactness of the normalized homeomorphisms. At any point of a graph the nearby graph germ is consequently in the small deformation germ of Section 1.

By the trace-almost-everywhere rank bound and the graph representation, almost every contributing graph has a point with deformation rank at most $`r`$. The rank is at least $`r`$ by containment of the graph germ. It is invariant along the entire graph. Discard the null family, including graphs with empty restriction. At any intersection of two remaining graphs the common local deformation manifold has dimension $`r`$, so both germs are open in it. Thus the disks are compatible.

These local representations give the claimed laminar current. For example cover the full-measure open regular locus by countably many smaller boxes with trace-null boundaries. Use their disjoint open pieces obtained by subtracting earlier closed boxes. Restrict each graph to the relevant open piece, splitting its parameter domain into disjoint dyadic polydomain interiors (products of squares) up to volume-zero boundaries. One can take maximal dyadic cubes with closure inside the preimage, a countable measurable procedure. This gives compatible holomorphic disks and loses no mass. The argument works on the original moduli charts as well as with critical markings.

### 5. Generic exclusions

For each fixed finite list of times the existence of a critical orbit coincidence of the indicated type is algebraic on the simple locus by finite projection. It is proper. For polynomials take $`tP`$ with simple criticals and nonzero critical values of distinct moduli, $`t`$ large. Iterates at different positive times have different growth orders, and at the same positive time have distinct leading moduli. Such $`P`$ exist since the critical values vary independently to first order by interpolation at the simple criticals.

For rational maps use

```math
f_\epsilon(z)=a z+\sum_{j=1}^{d-1}\epsilon^2/(z-z_j)
```

with $`0<a<1`$ and distinct nonzero $`z_j`$ having disjoint scaling orbits. The $`2d-2`$ critical points are $`z_j\pm\epsilon/\sqrt a+O(\epsilon^2)`$, with values $`az_j\pm 2\epsilon\sqrt a+O(\epsilon^2)`$. Through any prescribed finite list of later times the leading centers are $`a^t z_j`$ and the nonzero splitting coefficients are multiplied by $`a`$ at each further step, since these centers avoid the poles. This rules out every indicated equality for sufficiently small nonzero $`\epsilon`$. A superattracting cycle gives a periodic critical. Critical collisions, fixed-point discriminants and nontrivial automorphisms are also proper in full moduli (for the last one generic maps have distinct fixed-point multipliers and at least three fixed points).

## Part II. A counterexample to the analytic exceptional-set assertion

### 6. Curves that would have to be plaques

We work in quartic polynomial space with one escaping critical point. Near parameters with three simple criticals call the other two $`c_+,c_-`$. On the support of $`T_{\rm bif}^2`$ here both orbits are bounded. Indeed if one also escapes, only one individual activity current can be nonzero locally, and its square vanishes. The bound on bounded orbits is uniform locally by an escape radius.

Suppose we have a flow box for a locally uniformly laminar $`T_{\rm bif}^2`$. If the two criticals land transversely on repelling periodic points, the parameter belongs to the support by Buff–Epstein (Theorem 3.5 in the survey). Moreover the resulting smooth simultaneous-relation curve is a plaque germ. On any plaque the orbit functions are locally uniformly bounded. A relation to a repeller at one point must hold along the plaque. Otherwise in the first nonzero Taylor degree of the difference, further returns multiply its coefficient by arbitrarily large powers of the repelling multiplier, contrary to Cauchy estimates. The two relations therefore hold on the plaque, and dimensions agree.

It follows that a smooth curve obtained as a locally uniform limit of parametrized transverse relation curves, with nonconstant limiting parameterization, must also be a plaque germ wherever there is a flow box. Indeed restrict to a small connected source disk with images in the box. Each approximating disk lies in one plaque by the preceding argument. Plaques in a lamination vary continuously in the transverse parameter. In particular, if two such limit curves meet with different germs, **there is no flow box there**. No statement about a.e. plaques would imply this step.

### 7. A supply of parabolic surfaces in a common bounded region

Use the family

```math
f(z)=z^3+e z^4-3u^2z+c . \tag{10}
```

For $`0<|e|`$ small, $`|c|\le3`$ and $`|u|`$ small the outer critical point near $`-3/(4e)`$ escapes, uniformly on compact subranges of $`e\ne0`$. Indeed its value has magnitude comparable to $`|e|^{-3}`$, well outside the escape radius $`O(1/|e|)`$. At $`u=0`$ the two other criticals coincide at zero. They split as $`c_\pm=\pm u+O(u^2)`$ locally. These are full local coordinates in marked space near the collision. Translation puts the nearby inflection point at zero and scaling normalizes the cubic coefficient, with locally fixed choices. In unmarked space use $`u^2`$ instead of $`u`$. At the double critical map there is no nonidentity commuting affine map, since it would fix both distinct critical points of different multiplicities.

We need simple parabolic cycles of arbitrarily many different prime periods $`q`$ on $`u=0`$, with $`e`$ staying away from zero. We record the details.

**Starting at $`e=0`$.** For $`P_c(z)=z^3+c`$ there are multiplier-one cycles of exact period $`q`$ for arbitrarily large primes $`q`$. Indeed the discriminant in $`z`$ of $`P_c^q(z)-z`$ has degree $`2q3^{q-1}`$ in $`c`$. Up to sign it is the product of $`(P_c^q)'(z)-1`$ over the $`3^q`$ roots with multiplicity. For large $`|c|`$ all orbit points have modulus comparable to $`|c|^{1/3}`$, by the escape estimate and $`|z|^3=|P_c(z)-c|`$, giving this degree. The only lower-period roots contributing for prime $`q`$ are fixed points of multiplier a $`q`$th root of unity. There are at most two choices of fixed point for each multiplier since it is $`3z^2`$. At multiplier one the discriminant order per such point is one by the simple double root and the transverse constant term (the parameter derivative of the iterate there is $`q`$). At a primitive $`q`$th root the order is $`q`$. Here is the local calculation. Fatou's petal bound gives exactly one cycle of petals, hence the order of the zero of $`P^q-\mathrm{id}`$ there is $`q+1`$. In coordinates centered at the moving fixed point divide by the fixed-point factor. The constant coefficient of the quotient crosses zero simply, since the fixed-point multiplier has nonzero derivative in $`c`$ there. Its $`q`$ small roots have distinct nonzero leading coefficients times the $`q`$th root of the parameter displacement. Including the fixed root gives discriminant order $`2\binom{q+1}{2}/q=q`$. The resulting bound $`2+2(q-1)q`$ is too small for the degree. All the exact-period parabolics are simple since there is just one finite critical point. These cycles and the critical orbit are in $`|z|<3`$, with $`|c|<3`$.

**Continuation.** Fix a single small $`e_0>0`$. For $`|e|<e_0`$, $`u=0`$, $`|c|\le3`$, we have $`|f(z)|>3`$ on $`|z|=3`$. Consider the analytic equations

```math
f^q(z)=z,\qquad (f^q)'(z)=1
```

with $`|c|<3`$ and all cycle points in $`|z|<3`$. Their projection to $`|e|<e_0`$ is proper with finite fibers. No cycle can touch the circle in a limit with all orbit points in the closed disk. Also the immediate basin of such a parabolic orbit stays inside the disk, with all forward iterates inside. To see this, start in a small attracting petal and follow a path in that immediate component. All sufficiently late iterates of the compact path lie near the orbit, uniformly. At a first exit for any of the finitely many remaining times, some iterate would lie on the circle while the next stayed in the closed disk, impossible. Fatou's theorem puts a critical point in the immediate basin and only zero is available. Thus $`c=f(0)`$ cannot reach $`|c|=3`$ even in a limit (apply the same argument to the limiting cycle). This proves properness. Each fiber is a compact analytic set in the two affine variables $`c,z`$, hence finite.

Through any of the exact-period points at $`e=0`$ there is a curve component, since there are two equations in three variables. It projects onto the parameter disk by properness and finiteness. On its normalization the period is exact outside a discrete set. At exact-period points the parabolic is simple, again by the one available critical orbit and the petal bound. Both critical orbits in the finite plane tend to the parabolic or infinity, so all the other periodic orbits are repelling. For this last standard fact one can also expand the hyperbolic metric off the closed postcritical set. The inverse image of its complement is a proper subset giving a covering, so the metric strictly expands at periodic points there by Schwarz–Pick. Here the postcritical set is countable with only the cycle and infinity as possible limit points, and has a preimage outside itself, for instance from the nonrepeating escaping orbit for $`e\ne0`$.

The three inner fixed points stay in the disk by Rouché and the fourth is near $`-1/e`$. Mark one inner and the outer fixed point, with multipliers $`\mu,\lambda`$ respectively. On the exact-period continuation the ratio

```math
R=\log|\lambda|/\log|\mu| \tag{11}
```

is nonconstant on every open complex patch. Indeed continue the markings on a finite cover of the smooth parameter curve, avoiding discrete exceptions. Toward the original cubic, $`\mu`$ tends to a finite repelling multiplier and $`|\lambda|`$ tends to infinity. Use real-analytic continuation. Removing discrete points from a connected Riemann surface does not disconnect it.

**Transverse unfolding.** We justify that near a generic point of this continuation we may use coordinates $`(u,e,t)`$ with the simple parabolic surface $`t=0`$ and a genuine transverse splitting parameter $`t`$. Write the cycle as $`z_i=f^i(z_0)`$, and $`b_i=1/(f^i)'(z_0)`$, with cyclic indices. The derivative of $`f^q(z_0)-z_0`$ in a variation $`h`$ of $`f`$ is

```math
\ell(h)=\sum_{i=0}^{q-1} b_i h(z_i)/f'(z_i).
```

At $`u=0,e\ne0`$ this functional cannot vanish on both $`1,z^4`$. Otherwise it vanishes also on the infinitesimal affine conjugacies $`f'-1,zf'-f`$ and therefore on $`z^2,z^3`$. Set $`Q(z)=\sum b_i/(z-z_i)`$, the coefficient of a quadratic differential. Apply residues to $`Q(z)h(z)/f'(z)`$ for $`h=1,z^2`$, both having zero residue at infinity. The cycle residues sum to $`\ell(h)`$. At zero the factor $`z^2`$ clears the double critical denominator, so the residue at the outer critical point of $`Q/f'`$ vanishes, and then so does the residue at zero. Under pushforward the simple poles at cycle points reproduce themselves with coefficients $`b_{i+1}`$. At critical values the possible poles are at most simple with coefficient the sum of these critical residues (use a local power coordinate or integrate around the value). Thus $`f_*Q=Q`$, since the difference has no finite poles and both coefficients tend to zero at infinity.

This is impossible. The pushforward of an $`O(1/z)`$ coefficient is $`O(|z|^{-2+1/4})`$ at infinity, hence the invariant rational coefficient is $`O(z^{-2})`$. Its $`z^{-2}`$ coefficient is divided by 4 under pushforward, so it is actually $`O(z^{-3})`$. The quadratic differential is now integrable. Equality in the triangle inequality for the pushforward norm forces the inverse-branch contributions to point in the same direction almost everywhere, so $`f^*Q/Q`$ is a positive real constant by holomorphicity off the zeros and poles. This contradicts the order at the totally ramified infinity, since the order of a quadratic differential there under pullback changes from $`a`$ to $`4(a+2)-2`$, with $`a\ge-1`$.

Thus the double-critical parabolic equation is reduced and smooth there after solving for the orbit point via the simple tangency. At ordinary projection points to $`e`$ the parameter $`c`$ unfolds it transversely. We may choose such points with $`e_0/3<|e|<2e_0/3`$ for every prime under consideration. Locally write $`c=c_*(u,e)`$ on the parabolic surface. In particular these points have an accumulation point **inside quartic moduli with an escaping critical**, by compactness and $`e`$ bounded away from zero.

### 8. The equation on a parabolic surface

Work near one such double-critical parameter, on the simple parabolic surface $`H`$, with local coordinates $`(u,e)`$. Let $`A`$ be an attracting coordinate for the return $`f^q`$ at one cycle point, and $`\Psi`$ the entire outgoing parameterization, with

```math
A\circ f^q=A+1,\qquad \Psi(w+1)=f^q(\Psi(w)).
```

Choose the same fixed number $`j\ge1`$ of initial iterates for the two criticals to reach a common attracting petal. This is possible at the collision and remains so locally on $`H`$. Write $`a_\pm=A(f^j(c_\pm))`$. All these data are holomorphic locally, with normalizations as in Section 11. In particular

```math
a_+-a_-=u^3 a(u,e),\qquad a(0,e)\ne0 . \tag{12}
```

Indeed the first critical values differ by $`-4u^3+O(u^4)`$ and the subsequent finite orbit and the attracting coordinate have nonzero derivative along it. The double critical lies in the basin and never returns to a critical point.

Call $`w_i(u,e)`$ an outgoing mark if $`\Psi(w_i)`$ lands after finitely many iterates on a specified repelling fixed point. Such marks exist for both fixed points of Section 7. The nonconstant entire function $`\Psi`$ cannot omit a repeller, since it would also omit its infinite backward orbit for $`f^q`$. At any such mark the derivative of the landing map in $`w`$ is nonzero. Indeed $`\Psi`$ is obtained by forward iteration from a univalent repelling petal, and no critical point of the polynomial can lie on this prehistory since they are all in Fatou basins. This remains true locally on $`H`$ and the marks continue holomorphically.

For one mark of each kind consider the curve on $`H`$

```math
a_+-a_-=w_1-w_2 . \tag{13}
```

**Claim.** At a smooth zero with nonzero differential of (13) and $`u\ne0`$, its germ must be a plaque wherever the uniform structure holds.

Use the simple parabolic transition in Section 11 with phase $`\sigma`$. In the variables $`(u,e,\sigma)`$ let the transverse parameter tend to zero according to that transition. The two holomorphic conditions of hitting the chosen fixed points, after $`j`$ initial iterates, $`N`$ returns and the respective fixed landing times, converge locally uniformly to

```math
f^{l_1}(\Psi(a_++\sigma))=p_1,\qquad
 f^{l_2}(\Psi(a_-+\sigma))=p_2 ,
```

where $`p_i`$ are the marked repellers. Near the common phase in (13) these limiting equations are equivalent with multiplicity one to $`a_++\sigma=w_1,\ a_-+\sigma=w_2`$. They have rank two by the differential hypothesis. By holomorphic convergence and the implicit function theorem on a smaller neighborhood their common curve is a limit of transverse common curves. For finite large $`N`$ the phase is a local coordinate in the transverse direction. Projection back to the quartic family gives the required locally uniform limit of curves in Section 6. This proves the claim.

### 9. Accumulating crossings

We use two elementary features of repelling inverse branches.

First, take an outgoing mark $`w`$ landing on $`p`$ of multiplier $`\lambda`$. There are different outgoing marks landing on the same point with

```math
w_m-w=C\,\lambda^{-m}(1+O(\lambda^{-m})),\qquad C\ne0, \tag{14}
```

locally holomorphically in the surface parameters. In fact choose a different finite preimage of $`p`$ in its linearization neighborhood, apply the local inverse branch $`m`$ times and pull back through the local biholomorphism $`f^l\circ\Psi`$ at $`w`$. The same construction can use a preimage of the **other** fixed point to produce marks of that type approaching $`w`$. Existence of the nearby preimages follows from density of the backward orbit of a nonexceptional point in the Julia set. They are regular since the criticals are in the Fatou set. Formula (14) follows in the linearizing coordinate, with a nonvanishing holomorphic leading factor.

Choose $`w_1`$ landing on the outer fixed point and $`w_{2,m}`$ landing on the inner one by this second construction, approaching $`w_1`$. Then (13) becomes

```math
u^3 a(u,e)=C(u,e)\lambda(u,e)^{-m}(1+O(\lambda(u,e)^{-m})),\qquad C(0,e)\ne0 .
```

On a small simply connected $`e`$ disk it has smooth graphs $`u=u_m(e)\ne0`$ with nonvanishing equation differential, tending to zero. Indeed put $`u=\lambda(0,e)^{-m/3}v`$ with a local logarithm and divide by $`\lambda(0,e)^{-m}`$. On bounded $`v`$ sets the equations converge holomorphically to $`a(0,e)v^3=C(0,e)`$ since $`m|u|\to0`$ uniformly. Choose one simple branch and shrink the disk. The graphs include infinitely many distinct germs since they tend to zero without equaling it. By (11) and smooth convergence of the graphs, shrinking near an $`e`$ value with nonzero differential of (11) ensures that $`R`$ varies with nonzero differential on each of the graphs for large $`m`$.

Now fix such a graph $`G`$ and its pair of marks. We show every point of $`G`$ is a limit of genuine crossings. Apply (14) separately to both marks, retaining their respective target types. On $`G`$, in coordinate $`e`$, denote local logarithms of the two multipliers by $`P,Q`$. The two changes of marks are

```math
C_1 \exp(-bP)(1+o(1)),\qquad C_2 \exp(-hQ)(1+o(1)),
```

where $`b,h`$ are large positive integers. These estimates are holomorphic locally with nonzero $`C_i`$. At any prescribed point $`\zeta`$ on $`G`$ choose $`h`$ nearest to $`bR(\zeta)`$. The real part of

```math
bP-hQ-\log(C_1/C_2)
```

at $`\zeta`$ is bounded, and its imaginary part can be made bounded by subtracting a multiple of $`2\pi i`$. Its derivative divided by $`b`$ tends to $`P'(\zeta)-R(\zeta)Q'(\zeta)\ne0`$, precisely because $`R=\Re P/\Re Q`$ has nonzero differential. Thus the two changes are equal at a simple zero of their difference within $`O(1/b)`$ of $`\zeta`$. Explicitly in the variable $`b(e-\zeta)`$ the logarithmic equation including the $`o(1)`$ corrections is a bounded constant plus a linear function with slope bounded away from zero plus $`o(1)`$ uniformly on fixed disks. Rouché on a sufficiently large fixed disk gives one simple zero.

At this point (13) holds for both the original and the altered pair of marks. The change has a simple zero **along** $`G`$, so the two curves are smooth with different tangents. Both are forced by Section 8 and cannot meet in a uniform lamination. This proves the asserted accumulation of failures.

### 10. No analytic exception suffices

Suppose there is a proper relatively closed analytic exceptional set in a connected neighborhood of an accumulation parameter from Section 7, with the uniform assertion off that set. Shrink around the accumulation parameter inside the escape region. Infinitely many of the double-critical parabolics of distinct prime periods belong to this neighborhood. Pull back the exceptional set to marked coordinates as necessary. At each of these parabolics use a small surface patch as above. Closedness and Section 9 force the set to contain each $`G`$ there. Holomorphicity then forces it to contain a surface patch: at each fixed $`e`$ the graph values approach zero through infinitely many nonzero values, so apply the one-variable identity theorem in $`u`$. The conclusion extends to the double-critical parameter by the identity principle on the local parabolic surface, including if we shifted the center a little to have $`dR\ne0`$. In unmarked coordinates the same containment follows by the finite map.

A proper analytic subset has only finitely many local hypersurface components in a sufficiently small neighborhood of the accumulation parameter. A component containing a surface patch of period $`q`$ lies in the algebraic locus where $`f^q`$ has a fixed point of multiplier one, by the identity principle or the discriminant. No one component can contain the patches through two of our chosen double-critical parameters of distinct prime periods. At either parameter its only nonrepelling finite cycle is the designated parabolic one. This contradicts local finiteness and proves the counterexample.

### 11. Details of the simple parabolic transition used in Section 8

We include the parameter-uniform version to specify the unfolding and phase used in the argument. This is the classical Douady–Lavaurs passage. Write $`\xi=(u,e)`$ for the spectator parameters. Center the local return at the midpoint of its two nearby fixed points, using Weierstrass preparation, and scale to normalize its quadratic factor at the center. Since the constant term unfolds transversely, the negative squared half-separation in this coordinate is a holomorphic transverse coordinate $`t`$. The local return takes the form

```math
F(y)=y+(y^2+\epsilon^2)(1+B_\xi y+O(y^2+\epsilon^2)),\qquad t=\epsilon^2 ,
```

where the remainder denotes a holomorphic bound $`O(|y|^2+|\epsilon|^2)`$. This normal form follows by factoring $`F(y)-y`$ by the monic quadratic and making its unit equal to 1 at $`y=0`$ by a linear change. At zero parameter choose the incoming and outgoing coordinates asymptotic respectively to

```math
V_-=-1/y+(1-B_\xi)\log(-y),\qquad
 V_+=-1/y+(1-B_\xi)\log y
```

on sectors about the negative and positive axes. The additive errors tend to zero. These coordinates follow by iterating $`V_-`$ forward and subtracting the iteration count, and $`V_+`$ backward and adding it, since the translation error is $`O(|y|^2)`$. Indeed in $`-1/y`$ coordinates the corresponding iterates advance by $`1+O(1/|1/y|)`$ or retreat by the same rule, so the squared errors are summable on smaller petals uniformly in nearby $`\xi`$. The incoming coordinate is $`A`$, and the inverse outgoing coordinate extends to the entire $`\Psi`$ by forward iteration of the polynomial return, with the local changes of coordinate understood.

Set $`\epsilon=\pi/(N-\sigma)`$ for bounded complex $`\sigma`$. Then for incoming points in compact subpetals, including holomorphically varying ones with limit $`x`$, the $`N`$-fold return tends locally uniformly to $`\Psi(A(x)+\sigma)`$ in the original plane. Here is the estimate. Through the passage use

```math
U=\epsilon^{-1}\arctan(y/\epsilon),\qquad
 V=U+(1-B_\xi)\log(y^2+\epsilon^2)/2 .
```

Continue the branches through the center along the real passage for real positive $`\epsilon`$, then on the corresponding strips for the indicated small complex perturbations. More explicitly the inverse coordinates are

```math
y=-\epsilon\cot(\epsilon w),\qquad
 w=U+\pi/(2\epsilon),\qquad
 \log(y^2+\epsilon^2)=2\log(\epsilon/\sin(\epsilon w)),
```

with the logarithm continued from the central strip. At the two ends $`V+\pi/(2\epsilon)`$ and $`V-\pi/(2\epsilon)`$ tend respectively to $`V_-`$ and $`V_+`$. Taylor expansion, or integration of $`1/(y^2+\epsilon^2)`$ along the step, gives

```math
U(F)-U=1+(B_\xi-1)y+O(|y|^2+|\epsilon|^2),\qquad
 V(F)-V=1+O(|y|^2+|\epsilon|^2).
```

For the first estimate divide the quadratic along the step by its value at the start. The resulting ratio at fraction $`s`$ of the step is $`1+2sy+O(|y|^2+|\epsilon|^2)`$. This also gives the log correction and avoids any estimate involving distance to a pole separately.

For explicit uniform control start sufficiently deep in the incoming petal, with $`w`$ in a bounded neighborhood of a large positive number $`M`$ up to $`O(\log M)`$, after a fixed number of preliminary iterates if necessary. Up to half the passage, at step $`j`$ the lifted coordinate is

```math
w=M+j+O(\log(M+j)+1),\qquad |y|\le C/(M+j).
```

Indeed while $`|w-(M+j)|\le (M+j)/4`$ the inverse cotangent formula gives the second bound by $`|\sin(\epsilon w)|\ge c|\epsilon|(M+j)`$, for $`j`$ up to $`N/2+O(1)`$ and fixed large $`M`$. The first step estimate then gives the logarithmic bound by summation, closing the induction for large $`M`$. The lift is taken continuously along each short step, where the same estimates on the quadratic ratio apply. The backward passage from a fixed deep outgoing subpetal has the identical bound in $`\pi/\epsilon-w`$ under the local inverse. The deep starting points can be chosen with a fixed number of iterates uniformly on smaller parameter disks. Near the meeting time both lifts are in the central branch, with imaginary parts $`O(\log N)`$, as also follows from these bounds.

Compare the two halves in $`V`$. If the forward count is $`j`$ and the backward count $`l`$, the forward value minus $`j`$ plus $`\pi/(2\epsilon)`$ tends to $`A(x)`$, and the backward value plus $`l`$ minus $`\pi/(2\epsilon)`$ tends to the outgoing Fatou coordinate of the final point. This follows by dominated convergence of the translation errors, bounded in the deep part by $`C/(M+i)^2+C/N^2`$ at step $`i`$. Finite preliminary iterates are included using the translation equation for the zero-parameter coordinates. To allow arbitrary bounded outgoing coordinates, reserve a fixed large number $`l_0`$ of final forward iterates. Test the outgoing point before these iterates at inverse outgoing coordinate $`v-l_0`$ with $`v`$ near $`A(x)+\sigma`$. Take $`j=\lfloor N/2\rfloor`$, $`l=N-l_0-j`$. Equality at the meeting time is a holomorphic equation tending, after subtraction, to

```math
A(x)+N-\pi/\epsilon-v=A(x)+\sigma-v=0 .
```

The central $`V`$ is injective there since its derivative in the lifted $`w`$ variable differs from 1 by $`O(1/N)`$ on the central neighborhood. The simple-zero theorem gives the matching $`v\to A(x)+\sigma`$. Applying the reserved iterates proves the assertion, locally uniformly also in $`\xi,\sigma`$. In particular no constancy of the cubic coefficient of the return along the parabolic surface is assumed.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
