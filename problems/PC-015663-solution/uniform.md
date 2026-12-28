# A uniform test on noncompact leaves and bounds for the two transfers

We use the **original** space of marked frames. Write $`G=\mathrm{PSL}_2(\mathbb R)`$ and let $`M_j`$ be its compact saturated stratum of boundary quasicircle constant at most $`j`$, modulo the deck group $`\Pi`$. Use the right action given by the uniformizing metric of the actual $`k`$-disk. Write $`M=\bigcup_{j\ge1} M_j`$. It suffices to use integral $`j`$. The two derivations used in this paper are

```math
U=\left.\frac{d}{dt}\right|_0 R_{u_t},\qquad
V=\left.\frac{d}{dt}\right|_0 R_{v_t},\qquad
u_t=\begin{pmatrix}1&t\\0&1\end{pmatrix},\quad
v_t=\begin{pmatrix}1&0\\t&1\end{pmatrix},
```

where $`R_g H(x)=H(xg)`$. Thus the two horocycles have **opposite** directions in the Lie algebra. Set

```math
\mathcal D(b,c)=Ub+Vc .
```

The admissible coefficients are real continuous functions on $`M`$, smooth in the group variable with continuous group derivatives on every stratum. No transverse derivative occurs.

The earlier [large-set criterion](single-frame.md) has an important limitation. In (L), if the testing probability gives no mass to compact leaves, **every continuous $`F`$, including $`F=1`$, passes**. Indeed the construction of $`H_0`$ on the compact set avoiding the markers never uses a period. The argument below uses a different class of tests. The error is measured without truncation, and the two coefficients have a bound independent of the requested accuracy. In particular $`1`$ fails even the norm test on a probability giving full mass to noncompact leaves.

## 1. Statements

Call $`K\subset M_j`$ an admissible compact set if it is compact and, among the oriented boundary curves represented by its frames, at most countably many modulo $`\Pi`$ have **no** nonempty regular $`C^1`$ subarc. Here a regular arc has a continuously differentiable parametrization with nonvanishing derivative in a sphere chart. This condition depends only on the geometry of the frames. It requires no knowledge of closed surfaces. For example $`K`$ can include the entire round stratum $`M_1`$, arbitrary compact families of smooth boundaries, and compact parts of any countable collection of other leaves, provided the resulting set is compact.

For $`j>1`$ let $`A_j`$ be the frames whose boundaries are regular real analytic nonround Jordan curves. This is a dense saturated set in $`M_j`$ consisting only of noncompact leaves, as proved below. Let $`m_\circ`$ be the invariant probability on $`M_1`$ given by the natural Möbius-invariant transverse measure on oriented circles and Haar measure in the fibers. It gives full mass to noncompact leaves. Section 5 specifies a fixed probability $`\sigma_j`$ on each $`M_j`$, independent of $`F`$. It has full support, gives no mass to compact leaves and contains $`m_\circ`$ with weight at least $`1/2`$.

**Theorem A.** For a continuous real $`F`$ on $`M`$, in particular for a Hölder potential, the following are equivalent.

1. The closed periods are zero.
2. For every $`j>1`$ and every subset $`A\subset A_j`$ whose closure in $`M_j`$ is admissible,

```math
\inf_{b,c}\ \sup_{x\in A}|F(x)-\mathcal D(b,c)(x)|=0.
\tag{1}
```

3. For each $`j\ge1`$ there is a single pair $`B_j`$ on $`M_j`$ in every finite $`L^p(\sigma_j)`$ such that for every admissible $`K\subset M_j`$, every $`2\le p<\infty`$ and every $`\epsilon>0`$, one can choose admissible coefficients with

```math
\begin{aligned}
\|F-\mathcal D(b,c)\|_{\infty,K}&<\epsilon,\\
\|F-\mathcal D(b,c)\|_{L^p(\sigma_j)}&<\epsilon,\\
\|(b,c)-B_j\|_{L^p(\sigma_j)}&<\epsilon,\\
\|F-\mathcal D(b,c)\|_{\infty,M_j}&< e_j(F)+\epsilon ,
\end{aligned}
\tag{2}
```

where

```math
e_j(F)=\sup_{\nu}\left|\int F\,d\nu\right|,\qquad
 \|B_j\|_{L^p(\sigma_j)}\le C p\,\|F\|_{\infty,M_j}.
\tag{3}
```

Here $`\nu`$ runs over all $`G`$-invariant probabilities on $`M_j`$. The constant $`C`$ depends on the fixed action on the round stratum. In particular one can use the bound $`C p\,\|F\|_{\infty,M_j}+\epsilon`$ on the two continuous transfers irrespective of the test family. The last error in (2) attains the infimum in the limit, since every derivative sum integrates to zero against every such $`\nu`$.

In constant curvature [Section 7](#7-upper-triangular-derivatives-in-constant-curvature) gives another characterization using the geodesic and one horocycle derivative, including ordinary uniform convergence on the entire round stratum.

In (1) the test points themselves can thus **all be noncompact frames**, with no choices of periodic surface or period in the criterion. In (2) one sequence works for any prescribed countable collection of the compact tests on a stratum, by using successive finite unions, increasing $`p`$ and decreasing $`\epsilon`$. The errors are uniformly bounded on the entire stratum. On the round stratum one has ordinary uniform approximation everywhere, and an exact equation with controlled integrability,

```math
e_1(F)=0,\qquad F=U B_{1,1}+V B_{1,2}
 \quad\text{weakly for }m_\circ.
\tag{4}
```

The pair in (4) has an exponential tail by (3). The weak identity means integration by parts against functions smooth in the group variable. The same diffuse component of $`B_j`$ can be used for all $`j`$. This bound and equation hold for variable ambient curvature as well.

We do not assume that all invariant probabilities for arbitrary rough boundaries can be approximated by closed surfaces. In particular (2) does not set $`e_j(F)`$ equal to zero on a general $`M_j`$. Nor is the bound in (3) an $`L^\infty`$ bound on the coefficients. The equivalence answers the kernel question in the stated uniform and norm topologies. Apply it to $`F_1-F_2`$ to characterize equality of all periods.

**Theorem B (distance on compact tests).** For every admissible compact $`K`$ and arbitrary continuous $`F`$ the exact distance $`\inf_{b,c}\|F-\mathcal D(b,c)\|_{\infty,K}`$ is the supremum of the following numbers, with zero included.

* $`|\int F\,dm_\circ|`$ if $`M_1\subset K`$.
* $`|\int F\,dm_L|`$ for compact frame leaves $`L\subset K`$, with $`m_L`$ normalized Haar measure.

In particular a compact test can have a nonzero obstruction from an invariant probability concentrated on noncompact leaves. The proof of Theorem A also supplies the stronger simultaneous conclusions (2)–(4).

## 2. Geometric inputs and recurrence off the round stratum

We use [Alvarez, Lowe and Smith](https://arxiv.org/pdf/2412.14389), abbreviated ALS. By Theorem 2.2 the framed disks upstairs are a principal $`G`$-bundle over the oriented quasicircles of the specified bound. The quotient by $`\Pi`$ is compact on each stratum. By Sections 2.3.1–2.3.2, invariant measures lift to the product of a locally finite $`\Pi`$-invariant transverse measure on curves and right Haar on the fibers, in local trivializations. The product makes sense independently of the section since $`G`$ is unimodular. The fiber law is exactly uniformizing area times rotation probability up to normalization. A compact frame leaf is the quotient by the stabilizer of the oriented disk and gives a surface of the specified kind. Any smaller cocompact surface subgroup only changes an integral by covering degree. See also the geometric details in [the earlier argument](single-frame.md).

**Round measures.** ALS Theorems 2.11 and 2.12 give the ergodic alternatives on the round locus, namely $`m_\circ`$ and compact-leaf probabilities. There are only countably many compact leaves, by finite generation of the surface subgroups and uniqueness for the prescribed oriented boundary. The transverse measure of $`m_\circ`$ is nonatomic and fully supported, so the union of compact leaves is $`m_\circ`$-null. Under the zero-period assumption,

```math
\int F\,dm_\circ=0 .
\tag{5}
```

Indeed use the equidistributing sequence of ALS Theorem 2.17. For a frame function first average over rotations, which gives a continuous function on the base lamination, then lift back with rotation probability. The sequence lies eventually in one compact stratum. Thus passage to the limit is legitimate. If the full-support limit alone is used, it is necessary to know it has positive diffuse component in the ergodic decomposition. Theorem 2.17 gives the ergodic version directly and is the version we use.

**A recurrence lemma.** For every $`G`$-invariant finite positive measure on $`M_j`$, almost no frame has a nonround boundary containing a regular $`C^1`$ subarc.

Here is a proof that also deals with the distinction between the intrinsic uniformization and the reference metric. Denote the transverse measure by $`\tau`$. Use an auxiliary principal $`G`$-bundle over the same curves. A fiber consists of conformal maps $`\varphi`$ from the unit disk onto the designated Jordan side, with the right action by precomposition. Boundary extensions are understood. This model is used only for recurrence. Its quotient by $`\Pi`$ is compact, and $`\tau`$ times Haar induces a finite invariant measure there.

For details, choose three distinct boundary points and use their images to normalize by a Möbius transformation. The normalized conformal maps have quasiconformal extensions of uniformly bounded dilatation. Reflect across the unit circle and the target quasicircle, the latter reflection being obtained by conjugating circle reflection by a $`j`$-quasiconformal map. The reflected extension has dilatation at most $`j^2`$, and gluing across the source circle is valid by removability of the circle for such piecewise quasiconformal maps. Normalized quasiconformal compactness gives compactness of the family with the three images fixed, since the limits are homeomorphisms conformal on the disk and the boundary curves remain $`j`$-quasicircles. For the latter assertion also normalize the maps exhibiting the $`j`$ bound at the same three points by source automorphisms. The unnormalized bundle is the product of this compact family with the group of Möbius transformations, by the ordered image triple. The deck group acts on the latter factor as a uniform lattice. Local trivializations over curves may be obtained by normalizing a Riemann map at a fixed interior point with fixed derivative argument in a chart. Continuity follows from kernel convergence and the same boundary compactness (equivalently first normalize by a separated triple, then use the interior normalization). This proves the compact quotient and local finiteness assertions.

Take the disk translation with attracting endpoint $`1`$ and repelling endpoint $`-1`$, and its positive integral iterates. Use for normalization the triple $`1,i,-i`$. If $`\varphi(1)`$ is interior to a regular arc, the normalized translated curves approach the round locus. Indeed the three source points after translation approach $`1`$ with pairwise distances comparable to one another, as is seen in a half-plane coordinate. Their images have the same comparability by local quasisymmetry of the fixed quasiconformal extension. In a sphere chart center at $`\varphi(1)`$ and scale by the reciprocal of one of these distances. The resulting curves converge in spherical Hausdorff distance to the tangent line together with infinity. Locally this is the regular graph property, and the complement of the local arc leaves every bounded set. The three scaled images remain uniformly separated and bounded. Further normalization to the prescribed triple therefore takes place in a compact set of Möbius transformations. All limits are round, as claimed. In the compact quotient the Möbius factor can always be reduced to a compact set by deck transformations, with the same conclusion.

By Poincaré recurrence the set of nonround frames converging in distance to the closed round locus under these translations is null. For any nonround curve containing such an arc, a nonempty open set of its conformal frames has the required endpoint. This has positive Haar measure. Lift the null statement to the bundle and use Fubini in countably many trivializations. This proves the lemma. For measurability one may take the Borel convergence event just used and the set of base curves where its fiber has positive Haar measure, so no selection of arcs is necessary.

Consequently any finite invariant positive measure decomposes into a multiple of $`m_\circ`$, masses on compact leaves, and a remainder assigning mass zero to **every** admissible compact set. Indeed the other curves of a given test belong to countably many leaves, and an invariant probability cannot charge a noncompact leaf. A single such orbit is Borel by its continuous injective parametrization by the stabilizer quotient. Finite invariant mass there would give finite Haar volume, which implies compactness here by the uniform positive injectivity radius proved in [the return estimate](proof.md). The same decomposition applies to signed measures by the invariant Jordan decomposition.

## 3. Uniform distances and tests using only noncompact points

On a stratum use the restrictions of admissible coefficients on $`M`$. They are dense in the continuous functions there. Extend continuously by Tietze, then smooth along $`G`$ with a compactly supported approximate identity. All translates of such tests are again admissible. One can use either the marked smooth topology or the final topology on the union, as explained in [the continuity discussion](single-frame.md).

If a finite signed measure $`\nu`$ on $`M_j`$ annihilates every $`\mathcal D(b,c)`$, it is $`G`$-invariant. For instance integrate the derivative of $`R_{u_t}b`$ with respect to $`t`$ to get invariance under $`u_t`$, first on the tests and then by uniform density. The same holds for $`v_t`$, and the two subgroups generate $`G`$. The converse follows by differentiation. For the distance on $`K`$, extend any measure on $`K`$ by zero to $`M_j`$ and apply this observation. By Hahn–Banach and Riesz representation the distance equals the supremum of $`|\int F\,d\nu|`$ for invariant signed measures of total variation at most one supported in $`K`$. By Section 2 only the listed components in Theorem B can occur. A nonzero component requires its entire support in $`K`$. Taking each allowed probability separately proves the equality. The same argument on all of $`M_j`$, without using the classification, gives the optimal error $`e_j(F)`$.

Here are details on the test points in (1). For $`j>1`$ every $`j`$-quasicircle is a limit of analytic nonround ones with the same bound. Take a normalized map realizing the bound from the unit circle. Multiply its Beltrami coefficient by factors increasing to one from below and set it to zero on shrinking annuli about the unit circle. The normalized solutions converge uniformly by quasiconformal compactness and uniqueness. In detail their derivatives are bounded in local $`L^2`$ in image charts by the area and dilatation bounds. Under subsequential uniform convergence their weak derivatives pass to the limiting Beltrami equation since the coefficients converge in local $`L^2`$ by dominated convergence. The limiting normalized map is unique. The approximants are conformal near the circle and have strict dilatation slack. If an image is round, after a Möbius coordinate change send it to a slightly noncircular ellipse by a real linear map of arbitrarily small extra dilatation. Then use the inverse coordinate change. This proves density, also for frames by the principal bundle description.

A nonidentity deck element preserving a regular analytic curve would be loxodromic. Its two fixed points must lie on the curve by iteration. In coordinates placing them at zero and infinity it acts by complex dilation. Iterating the expansion magnifies the curve at zero to a line with infinity, after taking a subsequence for the rotation angles. Since the curve is unchanged it is round. Thus all leaves meeting $`A_j`$ have trivial stabilizer.

Suppose (1) holds. For any compact leaf $`L`$ choose $`x\in L`$, a stratum $`M_j`$ containing it with $`j>1`$, and a compact ball $`D_R\subset G`$ with $`xD_R=L`$. Choose $`x_l\in A_j`$ tending to $`x`$. The set

```math
A=\bigcup_l x_l D_R
```

lies entirely on noncompact leaves and its closure is contained in $`A\cup L`$ by compactness of $`D_R`$. Its closure is admissible. A uniform error on $`A`$ bounds the error on $`L`$ by continuity. Integration there gives zero period as the error tends to zero. Conversely zero periods imply (1) by Theorem B and (5). This already proves the first equivalence without the coefficient estimates below.

The uniform condition also has a direct obstruction on a **single noncompact leaf**. The measure $`m_\circ`$ is ergodic and fully supported on $`M_1`$, so almost every one of its orbits is dense there and noncompact. Indeed the saturations of each of countably many basic open sets have full measure. Pick such an orbit $`L_0`$. Then

```math
\inf_{b,c}\sup_{x\in L_0}|F-\mathcal D(b,c)|(x)
=\max\left\{\left|\int F\,dm_\circ\right|,
 \sup_{L\subset M_1\ {\rm compact\ leaf}}\left|\int F\,dm_L\right|\right\}.
\tag{6}
```

This follows by continuity and Theorem B. The first integral in (6) is required even if there is no compact round leaf.

## 4. Spectral gap on actual round frames

The following argument gives the accuracy-independent bound. We include the metric change since the right action need not be identified by simply matching frames in two ambient metrics.

First consider the reference hyperbolic model $`\Pi\backslash H`$, $`H=\mathrm{PSL}_2(\mathbb C)`$ with $`G`$ acting by right translation, as in ALS Theorem 2.6. This $`G`$-action on the orthogonal complement of constants has spectral gap, meaning there are no unit vectors almost invariant uniformly on every compact part of the group. To see this, the full $`H`$-action there has spectral gap by compactness of the quotient. Indeed convolution with a smooth compactly supported probability has compact integral kernel operator on the compact quotient. An almost invariant sequence would be precompact since the convolution changes it by $`o(1)`$, and a unit limit would be invariant. There are no nontrivial finite-dimensional unitary representations of $`H`$ by simplicity and noncompactness of its Lie algebra.

Now use [Ghosh, Gorodnik and Nevo, Theorems 4.5(2) and 4.6(2)](https://www.math.uzh.ch/gorodnik/papers/GGN3.pdf#page=25). The rank-one spectral gap gives a strongly $`L^p`$ representation for some finite $`p`$, hence a sufficiently high tensor power embeds in a multiple of the regular representation. This result applies equally via the finite central cover. Restrict the embedding to $`G`$. The regular representation of $`H`$ restricts to a multiple of the regular representation of $`G`$ by Haar disintegration over cosets. Since $`G`$ is nonamenable its regular representation has spectral gap, also with multiplicity. Almost invariant unit vectors for the original restriction would give such vectors in the tensor power by taking pure powers. This is impossible.

We transfer the gap as follows. Denote the two principal bundles over the oriented circles by $`E`$ (actual) and $`E'`$ (reference), with the same transverse measure times fiber Haar. Quotient measures may be normalized by different positive constants. Suppose $`f_n`$ were mean-zero unit almost invariant vectors on $`\Pi\backslash E`$. Lift them to $`\Pi`$-invariant functions. Their local $`L^2`$ norms on compact pieces upstairs are bounded by properness of the deck action. In any relatively compact local trivialization over a compact base piece $`J`$, for any compact $`W\subset G`$,

```math
\int_J\int_W\int_W |f_n(C,g)-f_n(C,h)|^2\,dg\,dh\,d\tau(C)\longrightarrow0 .
\tag{7}
```

Use $`h=gt`$, $`t\in W^{-1}W`$, and almost invariance on that compact set. Thus on each fixed compact part of a fiber chart the functions become close in local $`L^2`$ to a function of the base alone, by averaging over a fixed region of positive Haar volume.

Construct a bounded averaging operator $`T`$ from $`E`$ to $`E'`$ on the quotient spaces. Over a finite cover of the compact target quotient by small charts choose relatively compact lifts to $`E'`$ and local sections of $`E`$ over their projected base patches. In each such lift average the input over a fixed compact region of positive Haar volume in the corresponding $`E`$-fiber chart, using normalized Haar on that region. Combine by a continuous partition of unity of the target quotient. This gives a map on quotient functions since the choices were made in specified lifts. It preserves constants and is bounded on $`L^2`$ by Jensen, local product measures and bounded multiplicity on compact pieces upstairs. Construct $`T'`$ in the reverse direction in the same way.

For precision, on any compact lifted target piece only finitely many deck translates of the chosen lifts enter. Transport the averaging regions by those deck transformations and change to common base charts, splitting the compact piece into finitely many smaller pieces. The regions thus used all lie inside fixed compact parts of the input group coordinates and have uniformly bounded densities there. This uses continuity of bundle transitions, which act by left translation on fibers, and compactly subordinate supports. Formula (7) and Jensen therefore compare all these averages to one common local base average in $`L^2`$. This comparison is uniform also for the target points translated by any fixed compact subset of $`G`$, by enlarging the compact target pieces first. More explicitly, the squared discrepancy between any two of the averages over a base point is bounded by a fixed constant times the double integral in (7) at that base point, independently of the chosen regions. Consequently $`T f_n`$ is almost invariant on the reference quotient. Comparing back over the same base points gives $`\|T'T f_n-f_n\|_2\to0`$, again by (7), now integrating also in the initial group coordinate. A compact set of lifts covers either quotient. The reference gap forces $`T f_n`$ to approach constants in $`L^2`$. Since $`T'`$ is bounded and preserves constants, this contradicts the mean-zero unit normalization of $`f_n`$. This proves the gap for $`m_\circ`$ on the original marked frames.

## 5. Fixed probabilities and integrable transfers

For $`j=1`$ take $`\sigma_1=m_\circ`$. For $`j>1`$ take

```math
\sigma_j=\tfrac12m_\circ+\tfrac12\sum_{\ell\ge1}2^{-\ell}\eta_\ell.
\tag{8}
```

Choose frames $`x_\ell\in A_j`$ whose orbits are distinct with dense union, using Section 3 and second countability. One can select frames successively in a countable basis and discard repeated orbits. There are infinitely many such orbits, for example by small analytic perturbations of circles modulo the countable deck group. For $`\eta_\ell`$ push forward the law of

```math
x_\ell k a_t u_s,\qquad
 a_t=\operatorname{diag}(e^{t/2},e^{-t/2}),
```

with $`k`$ Haar probability on the rotation subgroup and $`t,s`$ independent standard normals, independent of $`k`$. By Iwasawa coordinates and trivial stabilizers this gives a law equivalent to intrinsic Haar on each indicated orbit. The orbit maps are Borel isomorphisms onto their images. Thus $`\sigma_j`$ is quasi-invariant, has full support and gives zero mass to compact leaves. The same proof works with arbitrary positive summable weights totaling $`1/2`$ and every such dense choice. This full-support law is used for coefficient and error control. Only its round component is claimed invariant.

On the nonround leaves of (8) define

```math
B_j(x_\ell k a_t u_s)=\left(\int_0^s F(x_\ell k a_t u_r)\,dr,\ 0\right).
\tag{9}
```

Its first component has $`U`$ derivative $`F`$ and modulus at most $`|s|\|F\|_{\infty,M_j}`$. This gives the required finite $`L^p`$ bounds there. The obstruction in (8) is on the diffuse round component. We next construct its two coefficients with the same order of bound.

Let $`A_U,A_V`$ denote averaging over the indicated horocycle flows with the symmetric triangular density $`w(t)=(1-|t|)_+`$. Put $`P=A_U A_V A_U`$ on $`M_1`$. These averages are positive self-adjoint contractions on $`L^2(m_\circ)`$, since the triangular law is the convolution square of the uniform law on $`[-1/2,1/2]`$. In particular $`P`$ is a positive self-adjoint contraction. By Section 4 there is $`\rho<1`$ with

```math
\|P\|_{L^2_0(m_\circ)}\le\rho .
\tag{10}
```

Indeed if the norm were one, mean-zero unit vectors with $`\langle Pf,f\rangle\to1`$ would satisfy $`\|A_Uf\|\to1`$ and $`A_Uf-f\to0`$ by positive contractivity. Then $`\langle A_V f,f\rangle\to1`$ too. Thus the mean squared translation differences integrated against $`w`$ tend to zero for both subgroups. They tend uniformly to zero on $`[-1/4,1/4]`$, by bounding a small translation difference by the sum of the differences for two parameters in $`[-1/2,1/2]`$ with the prescribed difference and averaging over their overlap. This implies almost invariance on every compact subset of $`G`$. In detail, the two short one-parameter segments generate $`G`$ and some fixed finite product contains a neighborhood of the identity. For example the three derivatives of the product $`u_s v_t u_r`$ at $`(0,t,0)`$ for a small nonzero $`t`$ span the Lie algebra, as is seen by translating the tangent vectors to the identity, and one can translate the resulting open set back. Compactness gives a uniform product length on compact sets. This contradicts the gap.

Write $`M_F=\|F\|_{\infty,M_j}`$. By (5), (10) and interpolation with the sup norm, for $`p\ge2`$,

```math
\|P^n F\|_{L^p(m_\circ)}\le M_F \rho^{2n/p}.
```

Hence $`H=\sum_{n\ge0}P^n F`$ converges in every finite $`L^p`$, with norm at most $`C p M_F`$ for $`p\ge2`$. To obtain two derivatives define

```math
J_U h=-\int w(t)\int_0^t R_{u_s}h\,ds\,dt
```

and similarly $`J_V`$. The interval shift gives $`U J_U h=(I-A_U)h`$, with the corresponding $`V`$ identity. These identities hold in the strong directional $`L^p`$ sense by continuity of the translation representations, and for continuous inputs the derivatives are continuous. Define

```math
B_j|_{M_1}=\big(J_U(H+A_V A_U H),\ J_V A_U H\big).
\tag{11}
```

The sum of the two derivatives telescopes to $`(I-P)H=F`$. All the operators used on $`H`$ are bounded independently of $`p`$ by integration of isometries, proving (3) and (4). Taking $`p`$ proportional to a tail threshold in Markov's inequality yields the exponential tail. Write $`B^{(N)}`$ for (11) with the first $`N`$ terms of the series. On $`M_1`$ it has continuous components with continuous indicated derivatives and

```math
\mathcal D B^{(N)}=F-P^N F.
\tag{12}
```


## 6. Approximating the function and the transfers simultaneously

Fix $`j,K,p,\epsilon`$ in (2), write $`Y=M_j`$, $`\sigma=\sigma_j`$, $`q=p/(p-1)`$ and $`B=B_j`$. We first prove a dual identity.

Suppose a finite signed measure $`\nu`$ on $`Y`$ and $`\phi=(\phi_1,\phi_2)\in L^q(\sigma)^2`$ satisfy

```math
\int \mathcal D(b,c)\,d\nu+
 \int (b,c)\cdot\phi\,d\sigma=0
\tag{13}
```

on all admissible coefficients. Decompose $`\nu=\nu_s+\nu_a`$ into its singular and absolutely continuous parts relative to $`\sigma`$. Then

```math
\nu_s\ \text{is invariant},\qquad
 \int F\,d\nu_a+\int B\cdot\phi\,d\sigma=0 .
\tag{14}
```


To see this let $`r_t(x)=xu_t`$. Integrate (13) on translates to obtain the measure identity

```math
(r_t)_*\nu-\nu=-\int_0^t(r_s)_*(\phi_1\sigma)\,ds.
\tag{15}
```

The tests used to derive it are uniformly dense in $`C(Y)`$. The right hand side is absolutely continuous by quasi-invariance and Fubini. By uniqueness of the Lebesgue decomposition the singular part is $`u_t`$-invariant, and the same argument applies to $`v_t`$. This proves its invariance. Equation (15) now holds for $`\nu_a`$ and can be restricted to each of the invariant Borel pieces of (8), including $`M_1`$. The restricted identity gives integration by parts also for bounded Borel functions with bounded pointwise derivative along the chosen flow, by testing (15), dividing by $`t`$, and taking the limit. Bounded derivative gives the domination and continuity along the flow required for this argument.

On an orbit in (9) apply this to the first component there multiplied by a smooth cutoff $`\chi(s/R)`$, equal to one on $`[-R,R]`$ in the $`s`$ variable, zero outside $`[-2R,2R]`$. The derivatives are uniformly bounded by $`C M_F`$ since the primitive grows at most linearly. Let $`R\to\infty`$ using dominated convergence on the derivative side and Hölder's inequality on the coefficient side. This gives the integral equality in (14) on that orbit. On the round part apply both directional identities to $`B^{(N)}`$. In (12) the remainder $`P^N F`$ tends to zero in $`L^2(m_\circ)`$ and is bounded by $`M_F`$. Its integral against the restriction of $`\nu_a`$ thus tends to zero, by truncating the $`L^1(m_\circ)`$ density. The coefficients converge in $`L^p(m_\circ)`$. Adding the identities proves (14), with absolute summability by finiteness of $`\nu`$ and Hölder's inequality.

Finally in

```math
C(Y)\times C(K)\times L^p(\sigma)\times L^p(\sigma)^2
```

take the linear space of tuples

```math
\big(D,D|_K,D,(b,c)\big),\qquad D=\mathcal D(b,c).
```

The desired open product of balls has center $`(F,F|_K,F,B)`$ and radii $`e_j(F)+\epsilon,\epsilon,\epsilon,\epsilon`$. If disjoint from the linear space it can be separated by a nonzero continuous functional vanishing on the latter. Write that functional as $`(m,n,h,\phi)`$ with the first two components measures. Set $`\nu=m+n+h\sigma`$, extending $`n`$ by zero from $`K`$. This gives (13). By (14) the value of the functional at the center equals $`\int F\,d\nu_s`$. By Section 2 the round and compact components of $`\nu_s`$ give zero. Its remaining invariant signed component gives no mass in total variation to $`K`$. Its norm is therefore at most $`\|m\|_{\rm TV}`$, since outside $`K`$ the singular part comes only from $`m`$, and the decomposition uses mutually singular components. By the invariant Jordan decomposition the absolute value at the center is at most $`e_j(F)\|m\|_{\rm TV}`$. This is strictly smaller than the variation available inside the open product of balls,

```math
(e_j(F)+\epsilon)\|m\|_{\rm TV}
 +\epsilon\big(\|n\|_{\rm TV}+\|h\|_q+\|\phi\|_q\big).
```

This contradicts separation. We obtain (2) for every allowed $`K`$, with (3) independent of $`K`$ and accuracy. Conversely (2) implies (1) by taking $`K=\overline A`$. This proves Theorem A.

## 7. Upper triangular derivatives in constant curvature

Here is an additional version closer to the upper triangular action. Suppose the ambient metric has constant curvature. Write $`X`$ for the $`a_t`$ derivative. Strengthen the condition on a compact test $`K`$ by requiring that all but countably many boundary classes are regular $`C^1`$ curves **everywhere**. This still allows the whole round stratum and the tests by sequences of analytic frames in Section 3.

**Theorem C.** Under this metric assumption the zero-period condition is equivalent to

```math
\inf_{b,c}\|F-Xb-Uc\|_{\infty,K}=0
 \tag{16}
```

on every such compact test in every stratum. In particular it holds uniformly on $`M_1`$. Equivalently one can test just subsets of the analytic nonround locus as in (1), with the strengthened closure condition. This assertion concerns ordinary uniform error. The simultaneous coefficient bounds in Theorem A are for the opposite horocycles.

As in Section 3 it suffices for sufficiency of the periods to show that every probability invariant under the upper triangular group and supported on $`K`$ integrates $`F`$ to zero. We give the three parts of that argument.

**Smooth nonround curves.** Every frame on such a leaf tends in distance to the round stratum under positive integer diagonal times. In fact its translates upstairs escape every compact part of the fiber. To take a convergent subsequence in the compact quotient we have to renormalize by divergent deck transformations. The images of the fixed curve then have only round noncollapsed limits. To check this last assertion, use the polar decomposition of the Möbius transformations as rotations on both sides of a dilation with factor tending to infinity. Pass to limits of the rotations. After the first rotations the curves converge in $`C^1`$. For a noncollapsed limit after dilation the curves must have points within a bounded multiple of the inverse dilation factor of zero. In a fixed local regular graph chart the rescaled curves therefore tend subsequentially to an affine line, by uniform continuity of the tangents. The rest goes to infinity. This proves the assertion, since convergence of renormalized frames upstairs gives an actual quasicircle as limit. Recurrence excludes mass on these nonround curves.

**Individual leaves.** A finite upper triangular invariant measure carried by one leaf projects to a measure annihilating the hyperbolic Laplacian on its base. Indeed on rotation-invariant functions the Laplacian is $`X^2-X+U^2`$ in the convention with nonpositive spectrum, by the upper half-plane formula at the identity and left translation. Test this on smooth compactly supported functions of the intrinsic base surface. Elliptic regularity gives a nonnegative integrable harmonic density. The positive injectivity radius bound and the mean value property make it bounded and hence square integrable. Such a harmonic function is constant, by testing against itself times squared cutoffs of gradient $`O(1/R)`$ on an exhaustion by balls. This excludes noncompact leaves. On a compact leaf the only horocycle-invariant probability is Haar, for instance by the uniform averages in [(1) of the earlier proof](single-frame.md). This deals with the countable exceptional leaves off the round part.

**Round stratum.** In the homogeneous model of Section 4 disintegrate the upper triangular invariant probability on this part into ergodic $`u_t`$ measures. By [Ratner's classification in the form of Mohammadi and Oh, Theorem 3.3](https://math.berkeley.edu/~amirmo/MC_product.pdf#page=8), these are Haar on the full quotient or right translates of compact $`G`$-orbit probabilities by a complex upper unipotent $`n_z`$. The real part of the translation can be absorbed by $`G`$. Under right translation by $`a_t`$ the latter probabilities become translates of the same compact-orbit probabilities by $`n_{e^{-t}z}`$, since $`a_t\in G`$. They tend to the unshifted ones as $`t\to+\infty`$. The full Haar probability is unchanged. By (5), zero periods and dominated convergence, the translated integral of $`F`$ tends to zero. The original probability is diagonal invariant, so its integral was already zero.

This exhausts the possibilities on the indicated tests and proves (16) by separation. Necessity follows by integration on a compact leaf, or by its approximation by noncompact frames as in Section 3.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
