# PC-7469 | A twelve-cycle K3 answer and a period construction at arbitrary length

The three-loop count needs a correction. For the generic full traintrack the Picard rank is **10**, leaving **12** independent rational contour classes modulo identically vanishing periods. We give a projector onto them, series in dual-conformal coordinates, and an all-length construction of a marked smooth model, integral cycles and convergent period series. The general construction is computationally expensive but does not require a guess of a Picard–Fuchs operator.

The [Vergu–Volk paper](https://arxiv.org/pdf/2005.08771) gives the twistor model and reports rank 9. The [public review dated 12 November 2026](https://pith.science/paper/2005.08771) already pointed out the moduli-count issue and proposed 10. We credit that observation. Below we verify dominance, prove that the counted parameters vary the surface, and use the resulting character spaces for period extraction. See [2301.07834](https://arxiv.org/pdf/2301.07834) for the traintrack differential forms.

## 1. Normalization by cross-ratios

Take the scalar loop form with a product of squared distances pairing the $2L+2$ external dual points in any fixed perfect matching. Each external point is incident to one propagator. The matching cancels its conformal weight, and each loop has four propagators. Take each residue with $`1/(2\pi i)`$ per small circle, fixing propagator order once. For the bare scalar form divide the result by the matching product. A change of matching multiplies the result by a known cross-ratio.

Here is an algebraic substitution for the external data in every formula below. Write $`d_{ij}`$ for the squared distances and use the projective null-cone model in six dimensions with lift pairing $`-d_{ij}/2`$. Rescale lifts so that the rescaled distances $`D_{1i}=D_{23}=1`$. Then for distinct $`i,j>1`$

$$
 D_{ij}=\frac{d_{ij}d_{12}d_{13}}{d_{1i}d_{1j}d_{23}}.
$$

These are products of cross-ratios, with Gram relations understood. Factor the Gram matrix $-D/2$ on a nonsingular six-column minor and recover the other columns by their pairings. Choose the factorization and orientation locally, use a generic affine chart and dehomogenize to recover ordinary four-coordinates. Equivalently identify the null quadric with the Klein quadric of lines in $\mathbb P^3$ by a fixed isometry to the wedge pairing on $\wedge^2\mathbb C^4$. All steps are algebraic. The initial orientation and marking remove the discrete ambiguity. The matching-normalized scalar form is unchanged by these frame choices up to the chosen orientation, by the four weights at each internal point.

## 2. Three loops and the rank

The middle loop is a line meeting two fixed skew lines. Its space $B$ is $\mathbb P^1\times\mathbb P^1$, with a line joining points $u,v$ on the two fixed lines. The three external lines at one end are in one ruling of a smooth quadric in $\mathbb P^3$. The end loop is in the opposite ruling. To meet the middle loop it suffices to choose one point of intersection of that loop with the quadric. A general end quadric contains no middle transversal: containment imposes three independent linear conditions on the quadric for a two-dimensional set of lines. Thus the two choices at each end give

$$
 S=\{w_1^2=\Delta_1,\ w_2^2=\Delta_2\}\longrightarrow B,\qquad
 \Delta_i=B_i(u,v)^2-A_i(u)C_i(v),
$$

where the quadric on the joining line has coefficients $`A_i,2B_i,C_i`$ of degrees $`(2,0),(1,1),(0,2)`$. Each square root has bundle degree $`(1,1)`$. In affine coordinates the holomorphic form is a constant in the cut variables times $`du\wedge dv/(w_1w_2)`$. The two sign involutions $`\iota_1,\iota_2`$ each act by minus one.

**Dominance.** For a general $`(2,2)`$ equation $\Delta$, take two distinct simple ramification values of the projection of its elliptic curve onto the first factor. The binary quadratics in $v$ at these two values are squares up to scale. Choose their square roots and interpolate in $u$ to a bilinear $`B_i`$. Then $`B_i^2-\Delta`$ is divisible by the quadratic vanishing at the two chosen values, leaving a quadratic solely in $v$. These are exactly the independent blocks of a quadric in $\mathbb P^3$. This proves dominance on the space of quadrics, hence also from its dense smooth open subset. Three lines of either ruling realize a smooth quadric. The ends vary independently. The two branch curves therefore are generically smooth and transverse, giving a smooth connected cover.

**Lower bound.** Denote by $`S_i`$ the cover with only the $`i`$th square root. Its Euler number is $`2e(B)-e(\Delta_i)=8`$, and $`h^1(\mathcal O)=h^2(\mathcal O)=0`$ by $`\mathcal O\oplus\mathcal O(-1,-1)`$. Thus its six independent degree-two classes are algebraic. Their pullbacks to $S$ for the two choices intersect in exactly the two classes from $B$: a class in both images is invariant under both involutions, hence pulled back from the quotient by averaging (rational coefficients). In particular $`\rho(S)\ge6+6-2=10`$. The full cover has trivial canonical bundle and irregularity zero by the double-cover formula and the four summands of its pushed structure sheaf, so it is K3.

**Upper bound at very general kinematics.** The two branch equations have $8+8$ projective parameters with six dimensions of connected base automorphisms. The stabilizer is finite for a generic pair. The two pullbacks of the rulings on $S$ each have exactly two sections, by projection formula using

$$
 \pi_*\mathcal O_S=\mathcal O\oplus\mathcal O(-1,-1)^{\oplus2}\oplus\mathcal O(-2,-2).
$$

Hence the surface with these two line bundles recovers the map to $B$ up to changes of bases, and its branch curves up to permutation. On a fixed K3 the line bundles are discrete and countable. Thus the image in K3 moduli has dimension ten. By local Torelli, an additional independent rational algebraic class gives an additional period hyperplane. More explicitly on a marked neighborhood the locus of rank at least eleven is a countable union of loci of dimension at most nine, since the lattice contains a polarization. It cannot contain this family. Consequently $\rho=10$ at a very general point. The configuration count in (3.13) of the twistor paper need not be the dimension of surface moduli.

## 3. Marked K3 periods and leading singularities

Use the integral operator

$$
 P_{--}=(1-\iota_{1*})(1-\iota_{2*}).
$$

Its image over $\mathbb Q$ is the twelve-dimensional simultaneous odd space. Indeed the other character spaces are exactly the sum of the two pullbacks above. They are orthogonal to the odd space by invariance of intersection. At a very general point the integral classes annihilated by the holomorphic form are precisely the algebraic classes by reality and the Lefschetz $`(1,1)`$ theorem. Thus **every nonzero rational class in the odd space has nonzero period** there.

Here are two compatible ways to specify a basis and evaluate it.

* Use the 22 ordered cycles of [our PC-12437 construction, §§2–4](https://github.com/QingyunQian/OpenProblemHunter/tree/c54862ce1ebdc7b21ed4faf97f4b78a60cd2479d/problems/PC-012437-traintrack-k3-period-basis), ordering fourth roots as $1,i,-1,-i$ and products lexicographically. It retains the two **end** loops. The incidence correspondence identifies the models on the open cut by taking the two intersection points, with the middle solution selected by the signed four-cut Jacobian. The smooth projective K3 models are isomorphic since birational smooth K3s are minimal. Apply $`P_{--}`$ to this list and keep the first twelve successively independent columns, using rational homology, never a test on approximate periods. Equivalently use the full matrix of pairings of projected cycles against the original basis and pivot on columns. Intersections or induced maps can be computed by the simplicial prescription below. For every retained index the answer is **four times** its original series, because $\Omega$ is odd in each sign. In the notation of that construction it is the matched external product times $`-4/(16L_A L_C)`$ times its beta series (1) or (2), in the residue order used there. Substitute §1 before expanding. The zero ruling periods drop out. This is a basis over $\mathbb Q$, with integral representatives.
* Alternatively use the simplicial basis below in the middle model. Both deck maps are polynomial sign changes in bundle charts. Use the same projection and column rule, with the scalar coefficient evaluated by the cut Jacobian below. This method needs no comparison of two markings.

For a chosen projected contour $\Gamma$ the leading singularity is the full tube over $\Gamma$, with all propagator circles in the fixed order. Its normalized value is $`\Pi_\Gamma=\int_\Gamma\Omega`$. To normalize the integral to one on it multiply by $`1/\Pi_\Gamma`$. Any such nonzero contour works. A single scalar cannot independently set twelve periods to prescribed values. The choice is analogous to the choice of elliptic contour in [2102.02210](https://arxiv.org/abs/2102.02210) and [2207.00596](https://arxiv.org/abs/2207.00596). A physical contour needs its own homology marking.

## 4. A smooth model for every length

Write $`G=\operatorname{Gr}(2,4)`$. Keep lines $`X_i\in G`$ for the loops and a marked point $`p_i\in\mathbb P^3`$ on **both** $`X_i,X_{i+1}`$ for every link. Impose that $`X_i`$ meet its own prescribed external lines. This avoids taking a singular determinant hypersurface as the working variety at a coincident adjacent pair.

Before the external conditions this is a smooth iterated bundle. Start with $`X_1`$, choose a point on it, then a line through that point, and repeat. Dimension is $`4+3(L-1)`$. The external conditions are independent general translates of the Schubert divisor pulled back at the specified factors. Transversality follows by varying each external line independently: for a fixed loop line, the meet equation has nonzero differential in the external line except at equality, and equality is excluded because a second external line there is skew to the first. Generic smoothness of the incidence projection gives dimension $L-1$. Nonemptiness can also be seen by choosing an end loop, then successively a transversal to the previous loop and two external lines, and at the last end solving the four-line problem. These choices work on the open set of general intermediate positions.

On the ambient product, incidence of a point with $`X_i`$ is the zero of a rank-two section with bundle $`\mathcal O_{p}(1)\otimes Q_i`$, where $`Q_i`$ is the Grassmannian quotient. Its determinant contributes two point degrees and one Plücker degree. Each marked point therefore receives four degrees, and each line receives four from incidences and external divisors together. This cancels exactly the canonical degrees of the product. Adjunction gives a nowhere-zero residue form. The locus $`X_i=X_{i+1}`$ has codimension two in the bundle since the next line through $`p_i`$ varies in a projective plane, and the same generic transversality dimension count applies on it. Off those loci the marked point is unique, so this is a small smooth model of the cut. Locally eliminating the point recovers the meet determinant: in a graph chart the difference of the two $2\times2$ matrices has a kernel vector $`(1,z)`$, and eliminating $z$ in the two row equations gives the determinant with the compensating residue Jacobian. This also identifies the extended form with the scalar maximal residue in the open chart.

For an explicit normalization on that chart use the $3L+1$ ordered scalar inverse propagators $`d_b`$ in loop coordinates, local coordinates $`\xi_1,\ldots,\xi_{L-1}`$ complementary to them, and the matched numerator $N$. The form is

$$
 \Omega=\frac{N\,d\xi_1\wedge\cdots\wedge d\xi_{L-1}}
 {\det\big(\partial(d_1,\ldots,d_{3L+1},\xi_1,\ldots,\xi_{L-1})/\partial(X_1,\ldots,X_L)\big)} .
$$

On other charts use the adjunction form fixed by this normalization on their common open set, or divide the two forms once at an ordinary point of each component. The determinant uses complex coordinates. Conformal cancellation and the incidence elimination show that there is no pole on chart changes.

## 5. An explicit all-length series

For completeness we give a general series with algebraic input and simplex factorials. This is slower than special-function formulas but avoids leaving periods as unknown initial constants. Put $m=L-1$.

1. Pick regular algebraic cross-ratio coordinates $`q_0`$ in a smooth chart of the parameter variety (one may enumerate algebraic points until the Jacobian tests pass). Use §1 and §4. Embed the compact real manifold underlying the cut in Euclidean space by Hermitian rank-one projectors on the homogeneous coordinates in each projective factor. These satisfy real algebraic equations. Take a finite semialgebraic triangulation, and use Smith reduction of the boundary matrices in dimension $m$ to obtain integral simplicial chains representing a basis modulo torsion. For the K3 option include the sign maps by triangulation of their graphs, using projection to each side to compute the induced map. Equivalently approximate the maps simplicially after subdivision. This is finite exact topology, with no period comparisons. Any choices of triangulation and basis specify a marking.
2. Subdivide until the image of each simplex lies in a small coordinate neighborhood. Replace its parametrization by the **affine** interpolation of its embedded vertices followed by nearest-point projection to the reference manifold. Use vertices algebraic over the base, possible by semialgebraic triangulation over real algebraic numbers. The replacement agrees across faces and is homotopic to the original by projecting the straight homotopy in a tubular neighborhood. This step avoids any differentiability assumption on the original triangulation.
3. Let $`R(z,q)`$ be nearest-point projection to the nearby fiber, in the same ambient coordinates. Locally solve $`f(y,q)=0,\ z-y=(D_y f)^t\lambda`$ for $`y=R(z,q)`$ and the normal multipliers, with independent local real defining equations $f$. At $z=y,\lambda=0$ the bordered Jacobian is invertible by full rank. Thus $R$ is real analytic and algebraic locally. The solution near each reference vertex is specified by $\lambda=0$. Compactness gives a common neighborhood and subdivisions small enough that each affine simplex and a neighborhood of $`q_0`$ lie in one such power-series domain about its first vertex. One may shrink by a certified implicit-function disk, for example by bounding the derivative of the fixed-Jacobian Newton map by $1/2$ on a polydisk and its center displacement by half the radius. The projections patch by uniqueness and give a continuous transport of the reference cycles. Hence their classes are flat.
4. For an oriented simplex let $`z=z_0+\sum_{j=1}^m s_j(z_j-z_0)`$ with $`s_j\ge0,\sum s_j\le1`$. Write

$$
 G_\sigma(s,q)=\Omega_q(R(z,q))\big(\partial_{s_1}R,\ldots,\partial_{s_m}R\big).
$$

Compute its Taylor coefficients by polynomial substitution in step 3: at each positive total degree multiply the negative residual by the inverse constant bordered Jacobian. Use the algebraic chart formula of §4. For a chain with coefficients $`n_\sigma`$ the series is

$$
 \boxed{\displaystyle
 \Pi(q)=\sum_{\sigma} n_\sigma
 \sum_{\alpha,\beta}
 [s^\alpha(q-q_0)^\beta]G_\sigma\,
 \frac{\prod_j\alpha_j!}{(m+|\alpha|)!}\,(q-q_0)^\beta .}
$$

Here the coefficient uses the holomorphic part of the real analytic expansion, treating conjugate increments as independent and setting them to zero. Indeed after integration the conjugate terms vanish since a holomorphic relative form paired with a flat closed cycle has holomorphic periods. Absolute convergence on slightly enlarged simplices justifies integration term by term, and the displayed factorial is the elementary simplex moment. All coefficients inside the sums come from algebraic operations. Continue by overlapping Taylor disks along a chosen path avoiding the discriminant. This determines both branch and marking at generic target kinematics.

This construction extends the cycles and the periods to every $L\ge4$, including a basis of the whole free middle homology. Zero periods are harmless there. There is no inference of a general Picard or Hodge rank from the number of external parameters.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
