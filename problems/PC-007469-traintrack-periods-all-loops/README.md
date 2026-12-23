# Explicit deck matrices and twelve marked periods of the three-loop traintrack K3

## Revised result

A simultaneous degeneration gives a 22-cycle marking with explicit signed permutation actions. The odd projector selects columns 3–6 and 7,9,…,21. Twelve normalized periods are checked against direct integrals at a smooth two-branch example. The rank statement concerns very general moduli. The earlier end-loop marking is not used.

### A replacement marking entirely inside this folder

Use the two square roots over the middle-loop quadric of §2 below. We replace the earlier end-loop list, whose identification on homology was unspecified. The order and matrices here refer **only** to the following marking. Put

```math
w_i^2=\Delta_i=f_i(u)g_i(v)+h_i^2 R_i(u,v),\quad
R_i=1+d_iuv,\qquad i=1,2 .
```

Homogenize to bidegree $`(2,2)`$. The monic $`f_i`$ are formed from consecutive **disjoint** pairs of the ordered roots $`(0,2,5,9)`$, and the $`g_i`$ from $`(0,3,7,12)`$. Use $`(d_1,d_2)=(.001,-.002)`$ and $`0<h_i\le .05`$, in particular $`(.04,.05)`$ for the check. Work with $`\omega=du\wedge dv/(w_1w_2)`$. Restore the common kinematic multiplier by the residue determinant of §5, i.e. evaluate the ratio of the cut form to $`\omega`$ at one nonsingular point. The numerical example tests the surface periods before this common multiplication.

At $`h_i=0`$ let $`C_u`$ carry both independent square roots of $`f_1,f_2`$ and similarly define $`C_v`$. Each connected fourfold cover of the sphere has genus one by Riemann–Hurwitz (four branch values, two simple ramification points at each). Its two sign changes act as minus the identity on $`H_1`$ since each quotient is rational. The central surface is the quotient of $`C_u\times C_v`$ by the diagonal Klein group, using products of the two sets of square roots. The map is finite and generically identifies exactly the diagonal orbits. Normality follows also from the isolated nodes of the complete intersection. At each of the four same-species root pairs $`(a,b)`$ for each $`i`$ there are two nodes, labeled by the sign of the other square root. Opposite-species crossings are transverse and smooth upstairs.

### The 22 cycles, in order

1. Columns 1,2 are the inverse images of a generic vertical and horizontal ruling, respectively.
2. Columns 3–6 are products, in lexicographic order, of the lifted circles around consecutive roots 1–2 and 2–3 in each variable (root indices start at one). Use center the midpoint, radius half the distance plus .4, start at the right endpoint and travel counterclockwise twice. Choose the sign of the product of the roots at the start by the principal square root of their product. These loops close on each double-root cover. Their images on the elliptic curve with square root of the quartic are nonzero multiples of the cycles about adjacent cuts. Those cycles intersect once up to sign: shrink to doubled intervals and separate them near their shared simple branch point in its square-root coordinate. The map to that elliptic curve is a finite isogeny after choosing origins, so the chosen loops span rational homology. Push the products to the diagonal quotient, then transport by the square roots of $`1+h_i^2R_i/(f_i g_i)`$ on the products.
3. Columns 7–22 are vanishing spheres, ordered by $`i`$, then by the smaller/larger root $`a`$ of $`f_i`$, then $`b`$ of $`g_i`$, then the sign $`+,-`$ of $`w_{3-i}`$. Here $`U=f_i(u),V=g_i(v)/R_i,W=w_i/\sqrt{R_i}`$ give $`W^2=UV+h_i^2`$. Orient by increasing $`\theta,\phi`$ in

```math
U=h_i\sin\theta\,e^{i\phi},\quad V=-\overline U,\quad W=h_i\cos\theta,\quad 0\le\theta\le\pi .
```

The positive other sheet starts with positive real value at the center.

These choices are independent. The two rulings pair with one another with intersection four. The product classes form a nondegenerate four-space by the tensor intersection form on the elliptic factors. Indeed on the smooth locus pullback after pushforward sums the four diagonal translates, all equal in product homology since both factors change sign. Perturbing representatives away from the finite fixed set gives the quotient intersection by dividing the pulled-back intersection by four. Rulings are orthogonal to products by degree. These six representatives avoid the nodes and retain the same intersections after smoothing. The sixteen local spheres are mutually disjoint with self-intersection $`-2`$ (the local complex quadric is the cotangent bundle of its real vanishing sphere with the complex orientation). They are orthogonal to the first six by disjointness. This proves rank 22 in the smooth K3, without testing numerical period rank.

For **each** involution the first two columns are fixed, the next four negated. On a consecutive two-sphere block of species $`i`$, the matrix of $`\iota_i`$ is $`-I_2`$ by $`\theta\mapsto\pi-\theta`$ and that of the other involution is the swap matrix $`S`$. The product action follows on the central fiber from acting on just $`C_u`$, and persists because the product subspace is orthogonal to the full vanishing space and specializes isomorphically. Thus

```math
P_{--}=0_2\oplus4I_4\oplus\bigoplus_{j=1}^8 2(I_2-S).
```

The selected twelve columns are independent and their periods equal four times the original ones. Divide the operator by four for the idempotent. This construction avoids a change-of-marking assumption about the middle solution in end coordinates.

### Explicit disks and periods

Here are useful bounds for this numerical marking. Divide absolute values of a quadratic by $`\max(1,|u|/20)^2`$ and analogously in $`v`$. Off all radius-$`1/4`$ root disks each normalized quadratic has magnitude at least $`7/16`$, by root separation or by the reverse triangle inequality outside radius 20. The normalized perturbation is at most $`.0025(1+.002\cdot400)=.0045`$. Consequently each branch lies over at least one of its own disks. In a single such disk with the opposite coordinate outside its corresponding disks, solve the quadratic for the near root by Rouché on the disk boundary. The root is unique and simple. Where both same-species coordinates are in their disks $`R_i`$ is nonzero and the displayed change to $`U,V`$ is nonsingular: $`|f_i'|\ge1.5`$, $`|g_i'|\ge2.5`$, and $`|d_i u g_i/R_i|<.05`$. The smoothed quadric there is regular. Where opposite species meet in opposite coordinate disks the two near-root equations define graphs strictly into the two disks. The composition maps a closed disk into its interior, so the fixed point is simple by Schwarz's lemma after moving the fixed point to zero. This proves transversality including the homogeneous charts. In particular the numerical verification uses a smooth fiber, without claiming that a particular algebraic sample certifies very general Picard rank.

For the four products expand **both** factors in the pulled-back integrand by

```math
(1+x_i)^{-1/2}=\sum_{k\ge0}\binom{-1/2}k x_i^k,\qquad x_i=h_i^2R_i/(f_i g_i).
```

On the stated circles every root is at distance at least .4. The preceding bounds ensure normal convergence, including integration of derivatives on smaller parameter disks. The leading term is the product of two elliptic periods. On each sphere set $`j=3-i`$ and

```math
F(U,V)=\frac{\sqrt{R_i}}{f_i'(u)(g_i'(v)-d_i uV) w_j}.
```

Solve the two local quadratic equations for $`u,v`$ with the stated center. They are analytic on $`|U|,|V|\le .18`$ by the same disk inequalities, and the other branch is nonzero there. Pullback of $`\omega`$ is $`2i h_i\sin\theta\,F(U,V)d\theta\,d\phi`$. Angular integration retains only equal powers, giving

```math
\int_{S_{iab,+}}\omega=8\pi i h_i\sum_{k\ge0}
[U^kV^k]F\,(-h_i^2)^k\,\frac{4^k(k!)^2}{(2k+1)!}.
```

The other sheet negates this. The parameter dependence of $`F`$ on the other smoothing is retained. The program checks the matrices exactly, compares eight-order binomial truncation with direct product integration and compares six diagonal Taylor terms by Cauchy sampling with direct sphere quadrature. It prints unprojected values for the selected columns, so multiply both columns of numerical comparisons by four for projected periods. Floating differences are diagnostics, not rigorous error estimates.

General nearby coefficients can be reached by continuation of these marked cycles. For an algebraic path use elimination of the singular and nontransverse incidence ideals in the four projective charts to locate the discriminant in the path parameter. Avoid it with a complex detour if necessary. For the simplex expansion in §5 take a step shorter than half the nearest discriminant distance and keep halving it until the stated Newton derivative and center inequalities hold on every simplex after subdivision. The implicit-function bounds are strict at zero after sufficient subdivision. Compact smooth subpaths admit a finite cover by such neighborhoods. Away from zeros or poles of the common prefactor this transports the same deck actions since the two labeled sign changes extend in the smooth family.

The three-loop count needs a correction. For the generic full traintrack the Picard rank is **10**, leaving **12** independent rational contour classes modulo identically vanishing periods. We give a projector onto them, series in dual-conformal coordinates, and an all-length construction of a marked smooth model, integral cycles and convergent period series. The general construction is computationally expensive but does not require a guess of a Picard–Fuchs operator.

The [Vergu–Volk paper](https://arxiv.org/pdf/2005.08771) gives the twistor model and reports rank 9. The [public review dated 12 November 2026](https://pith.science/paper/2005.08771) already pointed out the moduli-count issue and proposed 10. We credit that observation. Below we verify dominance, prove that the counted parameters vary the surface, and use the resulting character spaces for period extraction. See [2301.07834](https://arxiv.org/pdf/2301.07834) for the traintrack differential forms.

## 1. Normalization by cross-ratios

Take the scalar loop form with a product of squared distances pairing the $`2L+2`$ external dual points in any fixed perfect matching. Each external point is incident to one propagator. The matching cancels its conformal weight, and each loop has four propagators. Take each residue with $`1/(2\pi i)`$ per small circle, fixing propagator order once. For the bare scalar form divide the result by the matching product. A change of matching multiplies the result by a known cross-ratio.

Here is an algebraic substitution for the external data in every formula below. Write $`d_{ij}`$ for the squared distances and use the projective null-cone model in six dimensions with lift pairing $`-d_{ij}/2`$. Rescale lifts so that the rescaled distances $`D_{1i}=D_{23}=1`$. Then for distinct $`i,j>1`$

```math
 D_{ij}=\frac{d_{ij}d_{12}d_{13}}{d_{1i}d_{1j}d_{23}}.
```

These are products of cross-ratios, with Gram relations understood. Factor the Gram matrix $`-D/2`$ on a nonsingular six-column minor and recover the other columns by their pairings. Choose the factorization and orientation locally, use a generic affine chart and dehomogenize to recover ordinary four-coordinates. Equivalently identify the null quadric with the Klein quadric of lines in $`\mathbb P^3`$ by a fixed isometry to the wedge pairing on $`\wedge^2\mathbb C^4`$. All steps are algebraic. The initial orientation and marking remove the discrete ambiguity. The matching-normalized scalar form is unchanged by these frame choices up to the chosen orientation, by the four weights at each internal point.

## 2. Three loops and the rank

The middle loop is a line meeting two fixed skew lines. Its space $`B`$ is $`\mathbb P^1\times\mathbb P^1`$, with a line joining points $`u,v`$ on the two fixed lines. The three external lines at one end are in one ruling of a smooth quadric in $`\mathbb P^3`$. The end loop is in the opposite ruling. To meet the middle loop it suffices to choose one point of intersection of that loop with the quadric. A general end quadric contains no middle transversal: containment imposes three independent linear conditions on the quadric for a two-dimensional set of lines. Thus the two choices at each end give

```math
 S=\{w_1^2=\Delta_1,\ w_2^2=\Delta_2\}\longrightarrow B,\qquad
 \Delta_i=B_i(u,v)^2-A_i(u)C_i(v),
```

where the quadric on the joining line has coefficients $`A_i,2B_i,C_i`$ of degrees $`(2,0),(1,1),(0,2)`$. Each square root has bundle degree $`(1,1)`$. In affine coordinates the holomorphic form is a constant in the cut variables times $`du\wedge dv/(w_1w_2)`$. The two sign involutions $`\iota_1,\iota_2`$ each act by minus one.

**Dominance.** For a general $`(2,2)`$ equation $`\Delta`$, take two distinct simple ramification values of the projection of its elliptic curve onto the first factor. The binary quadratics in $`v`$ at these two values are squares up to scale. Choose their square roots and interpolate in $`u`$ to a bilinear $`B_i`$. Then $`B_i^2-\Delta`$ is divisible by the quadratic vanishing at the two chosen values, leaving a quadratic solely in $`v`$. These are exactly the independent blocks of a quadric in $`\mathbb P^3`$. This proves dominance on the space of quadrics, hence also from its dense smooth open subset. Three lines of either ruling realize a smooth quadric. The ends vary independently. The two branch curves therefore are generically smooth and transverse, giving a smooth connected cover.

**Lower bound.** Denote by $`S_i`$ the cover with only the $`i`$th square root. Its Euler number is $`2e(B)-e(\Delta_i)=8`$, and $`h^1(\mathcal O)=h^2(\mathcal O)=0`$ by $`\mathcal O\oplus\mathcal O(-1,-1)`$. Thus its six independent degree-two classes are algebraic. Their pullbacks to $`S`$ for the two choices intersect in exactly the two classes from $`B`$: a class in both images is invariant under both involutions, hence pulled back from the quotient by averaging (rational coefficients). In particular $`\rho(S)\ge6+6-2=10`$. The full cover has trivial canonical bundle and irregularity zero by the double-cover formula and the four summands of its pushed structure sheaf, so it is K3.

**Upper bound at very general kinematics.** The two branch equations have $`8+8`$ projective parameters with six dimensions of connected base automorphisms. The stabilizer is finite for a generic pair. The two pullbacks of the rulings on $`S`$ each have exactly two sections, by projection formula using

```math
 \pi_*\mathcal O_S=\mathcal O\oplus\mathcal O(-1,-1)^{\oplus2}\oplus\mathcal O(-2,-2).
```

Hence the surface with these two line bundles recovers the map to $`B`$ up to changes of bases, and its branch curves up to permutation. On a fixed K3 the line bundles are discrete and countable. Thus the image in K3 moduli has dimension ten. By local Torelli, an additional independent rational algebraic class gives an additional period hyperplane. More explicitly on a marked neighborhood the locus of rank at least eleven is a countable union of loci of dimension at most nine, since the lattice contains a polarization. It cannot contain this family. Consequently $`\rho=10`$ at a very general point. The configuration count in (3.13) of the twistor paper need not be the dimension of surface moduli.

## 3. Marked K3 periods and leading singularities

Use the integral operator

```math
 P_{--}=(1-\iota_{1*})(1-\iota_{2*}).
```

Its image over $`\mathbb Q`$ is the twelve-dimensional simultaneous odd space. Indeed the other character spaces are exactly the sum of the two pullbacks above. They are orthogonal to the odd space by invariance of intersection. At a very general point the integral classes annihilated by the holomorphic form are precisely the algebraic classes by reality and the Lefschetz $`(1,1)`$ theorem. Thus **every nonzero rational class in the odd space has nonzero period** there.

For a chosen projected contour $`\Gamma`$ the leading singularity is the full tube over $`\Gamma`$, with all propagator circles in the fixed order. Its normalized value is $`\Pi_\Gamma=\int_\Gamma\Omega`$. To normalize the integral to one on it multiply by $`1/\Pi_\Gamma`$. Any such nonzero contour works. A single scalar cannot independently set twelve periods to prescribed values. The choice is analogous to the choice of elliptic contour in [2102.02210](https://arxiv.org/abs/2102.02210) and [2207.00596](https://arxiv.org/abs/2207.00596). A physical contour needs its own homology marking.

## 4. A smooth model for every length

Write $`G=\operatorname{Gr}(2,4)`$. Keep lines $`X_i\in G`$ for the loops and a marked point $`p_i\in\mathbb P^3`$ on **both** $`X_i,X_{i+1}`$ for every link. Impose that $`X_i`$ meet its own prescribed external lines. This avoids taking a singular determinant hypersurface as the working variety at a coincident adjacent pair.

Before the external conditions this is a smooth iterated bundle. Start with $`X_1`$, choose a point on it, then a line through that point, and repeat. Dimension is $`4+3(L-1)`$. The external conditions are independent general translates of the Schubert divisor pulled back at the specified factors. Transversality follows by varying each external line independently: for a fixed loop line, the meet equation has nonzero differential in the external line except at equality, and equality is excluded because a second external line there is skew to the first. Generic smoothness of the incidence projection gives dimension $`L-1`$. Nonemptiness can also be seen by choosing an end loop, then successively a transversal to the previous loop and two external lines, and at the last end solving the four-line problem. These choices work on the open set of general intermediate positions.

On the ambient product, incidence of a point with $`X_i`$ is the zero of a rank-two section with bundle $`\mathcal O_{p}(1)\otimes Q_i`$, where $`Q_i`$ is the Grassmannian quotient. Its determinant contributes two point degrees and one Plücker degree. Each marked point therefore receives four degrees, and each line receives four from incidences and external divisors together. This cancels exactly the canonical degrees of the product. Adjunction gives a nowhere-zero residue form. The locus $`X_i=X_{i+1}`$ has codimension two in the bundle since the next line through $`p_i`$ varies in a projective plane, and the same generic transversality dimension count applies on it. Off those loci the marked point is unique, so this is a small smooth model of the cut. Locally eliminating the point recovers the meet determinant: in a graph chart the difference of the two $`2\times2`$ matrices has a kernel vector $`(1,z)`$, and eliminating $`z`$ in the two row equations gives the determinant with the compensating residue Jacobian. This also identifies the extended form with the scalar maximal residue in the open chart.

For an explicit normalization on that chart use the $`3L+1`$ ordered scalar inverse propagators $`d_b`$ in loop coordinates, local coordinates $`\xi_1,\ldots,\xi_{L-1}`$ complementary to them, and the matched numerator $`N`$. The form is

```math
 \Omega=\frac{N\,d\xi_1\wedge\cdots\wedge d\xi_{L-1}}
 {\det\big(\partial(d_1,\ldots,d_{3L+1},\xi_1,\ldots,\xi_{L-1})/\partial(X_1,\ldots,X_L)\big)} .
```

On other charts use the adjunction form fixed by this normalization on their common open set, or divide the two forms once at an ordinary point of each component. The determinant uses complex coordinates. Conformal cancellation and the incidence elimination show that there is no pole on chart changes.

## 5. An explicit all-length series

For completeness we give a general series with algebraic input and simplex factorials. This is slower than special-function formulas but avoids leaving periods as unknown initial constants. Put $`m=L-1`$.

1. Pick regular algebraic cross-ratio coordinates $`q_0`$ in a smooth chart of the parameter variety (one may enumerate algebraic points until the Jacobian tests pass). Use §1 and §4. Embed the compact real manifold underlying the cut in Euclidean space by Hermitian rank-one projectors on the homogeneous coordinates in each projective factor. These satisfy real algebraic equations. Take a finite semialgebraic triangulation, and use Smith reduction of the boundary matrices in dimension $`m`$ to obtain integral simplicial chains representing a basis modulo torsion. For the K3 option include the sign maps by triangulation of their graphs, using projection to each side to compute the induced map. Equivalently approximate the maps simplicially after subdivision. This is finite exact topology, with no period comparisons. Any choices of triangulation and basis specify a marking.
2. Subdivide until the image of each simplex lies in a small coordinate neighborhood. Replace its parametrization by the **affine** interpolation of its embedded vertices followed by nearest-point projection to the reference manifold. Use vertices algebraic over the base, possible by semialgebraic triangulation over real algebraic numbers. The replacement agrees across faces and is homotopic to the original by projecting the straight homotopy in a tubular neighborhood. This step avoids any differentiability assumption on the original triangulation.
3. Let $`R(z,q)`$ be nearest-point projection to the nearby fiber, in the same ambient coordinates. Locally solve $`f(y,q)=0,\ z-y=(D_y f)^t\lambda`$ for $`y=R(z,q)`$ and the normal multipliers, with independent local real defining equations $`f`$. At $`z=y,\lambda=0`$ the bordered Jacobian is invertible by full rank. Thus $`R`$ is real analytic and algebraic locally. The solution near each reference vertex is specified by $`\lambda=0`$. Compactness gives a common neighborhood and subdivisions small enough that each affine simplex and a neighborhood of $`q_0`$ lie in one such power-series domain about its first vertex. One may shrink by a certified implicit-function disk, for example by bounding the derivative of the fixed-Jacobian Newton map by $`1/2`$ on a polydisk and its center displacement by half the radius. The projections patch by uniqueness and give a continuous transport of the reference cycles. Hence their classes are flat.
4. For an oriented simplex let $`z=z_0+\sum_{j=1}^m s_j(z_j-z_0)`$ with $`s_j\ge0,\sum s_j\le1`$. Write

```math
 G_\sigma(s,q)=\Omega_q(R(z,q))\big(\partial_{s_1}R,\ldots,\partial_{s_m}R\big).
```

Compute its Taylor coefficients by polynomial substitution in step 3: at each positive total degree multiply the negative residual by the inverse constant bordered Jacobian. Use the algebraic chart formula of §4. For a chain with coefficients $`n_\sigma`$ the series is

```math
 \boxed{\displaystyle
 \Pi(q)=\sum_{\sigma} n_\sigma
 \sum_{\alpha,\beta}
 [s^\alpha(q-q_0)^\beta]G_\sigma\,
 \frac{\prod_j\alpha_j!}{(m+|\alpha|)!}\,(q-q_0)^\beta .}
```

Here the coefficient uses the holomorphic part of the real analytic expansion, treating conjugate increments as independent and setting them to zero. Indeed after integration the conjugate terms vanish since a holomorphic relative form paired with a flat closed cycle has holomorphic periods. Absolute convergence on slightly enlarged simplices justifies integration term by term, and the displayed factorial is the elementary simplex moment. All coefficients inside the sums come from algebraic operations. Continue by overlapping Taylor disks along a chosen path avoiding the discriminant. This determines both branch and marking at generic target kinematics.

This construction extends the cycles and the periods to every $`L\ge4`$, including a basis of the whole free middle homology. Zero periods are harmless there. There is no inference of a general Picard or Hodge rank from the number of external parameters.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
