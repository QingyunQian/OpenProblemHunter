# PC-15832 · Disjoint directions on every lattice surface and its finite translation covers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Unique ergodicity and spectral singularity of paired flows on each translation surface](https://openrsi.foundation/openrsi-physics/commons/p/PC-015832/)

**Partial result**

The paired flow is uniquely ergodic for almost every pair on each of these surfaces. The separate mean-zero maximal spectral types are mutually singular and each is singular to Lebesgue measure. The result uses a mean square bound for unit-width counts of cylinder periods on an individual lattice orbit.

The posted second question concerns Lebesgue singularity for observables on the product. Mutual singularity between the factors alone does not settle that question. I do not settle arbitrary surfaces.

## A fixed-surface disjointness theorem

Suppose $X$ is a lattice translation surface or a finite translation cover of one. Arbitrary finite branching over regular points is allowed. Then for Lebesgue-a.e. pair $(\theta,\phi)$ the simultaneous unit-speed flow on $X^2$ has only product area as invariant probability on the regular phase space. Moreover the two single-flow spectral types on $L^2_0$ are mutually singular, and each is singular relative to Lebesgue measure.

The distinction between a fixed surface and an almost-everywhere statement for an invariant measure on its orbit matters here. The latter does not allow one to prescribe the Euclidean norm used to read off the times. I work with that norm fixed.

### 1. A thin-shell estimate

Choose a periodic cylinder of area $a>0$ downstairs. We use all its affine images under the Veech group $\Gamma$. Their oriented waist vectors form a discrete parabolic orbit $Y=\Gamma v$. These standard lattice-surface facts follow from the Veech dichotomy and parabolicity of periodic directions, as in Smillie and Weiss. For a torus take primitive period vectors and a full-area cylinder. We may adjoin $-I$ by taking both orientations. There is a constant $b>0$ with
$$
|\det(w,w')|\ge b
$$
for nonparallel $w,w'\in Y$. Indeed in cusp coordinates stabilizing $e_1$ the nonzero lower-left entries are bounded away from zero by the disjoint cusp horoballs. Parallel vectors differ at most by sign, since the cusp stabilizer contains no dilation. Thus for lengths in $[R,2R]$ the angles are separated by $cR^{-2}$.

For each fixed arc $I$, sector counting gives
$$
\#\{w\in Y:R\le |w|\le 2R,\ \arg w\in I\}\sim c_Y |I|R^2,\quad c_Y>0.
$$
For completeness this leading term needs no assumption about residual spectrum. Apply radial counting of Burrin, Nevo, Rühr and Weiss (BNRW), Theorem 4.1, to $gY$ for every fixed $g\in SL(2,\mathbb R)$. The leading ball coefficient $C$ is independent of $g$. Thus $R^{-2}\sum_{w\in Y}\delta_{w/R}$ integrated against $\exp(-x^TAx)$ converges to the integral for $(C/\pi)\,dx$ for every positive definite matrix $A$, by radial integration for the ellipses and quadratic growth. These tests determine every subsequential vague limit. Indeed the Gaussian tails are uniformly controlled, and on the quotient by sign the span of these functions is a separating algebra vanishing nowhere. Apply Stone–Weierstrass to the finite measures weighted with an extra Gaussian, using evenness. Local boundedness gives vague precompactness, and arcs and annuli have null boundary for the limit. The following extra estimate concerns the **whole** annulus. For every fixed $D>0$,
$$
\int_{R-2D}^{2R+2D} \#\{w\in Y:\big||w|-r\big|\le D\}^{\,2}\,dr \ll_D R^3 . \tag{1}
$$

Here is the argument to preserve unit radial resolution. Put $Z(s)=\sum_{w\in Y}|w|^{-2s}$. By BNRW §3 it is a cusp Eisenstein series up to a constant and rescaling $d^{-2s}$ with $d>0$. It has simple real poles $1/2<s_j\le 1$ in the closed half-plane $\Re s\ge1/2$, finitely many, and
$$
\int_{-T}^T |Z(1/2+it)|^2 dt \ll (1+T)^2
$$
by their Theorem 3.7, property $(G_{1/2})$, weight zero. Choose a smooth compactly supported nonnegative function $h$ at least one on $[-3D,3D]$. The count in (1) is bounded for large $R$ by
$$
A_R(r)=\sum_{w\in Y}h(R\log(|w|/r)).
$$
Set $H_R(z)=R^{-1}\int h(u)e^{zu/R}du$. Mellin inversion gives $A_R(r)$ as the integral of $H_R(z) Z(z/2)r^z$ on $\Re z>2$ with factor $1/(2\pi i)$. Shift to $\Re z=1$ as in BNRW §4, using their strip estimate and rapid decay for each fixed $R$. Indeed on each dyadic interval $[T,2T]$ one can choose a height with $\omega(t)\ll T$ by their integral bound on $\omega$. Property $(G_1)$ then gives polynomial control along the horizontal segments at both signs of the height (with the corresponding factor of two in the Mellin variable). The crossed residues are $O(R^{-1}r^{2s_j})=O(R)$ on this interval. The remainder divided by $r$ is a Fourier inverse in $\log r$. Its squared norm in $dr/r$ over all positive $r$ is bounded by a constant times
$$
R^{-2}\int_{\mathbb R}(1+|t|/R)^{-6}|Z(1/2+it/2)|^2dt\ll1.
$$
The last inequality follows by dyadic summation. Restoring $r$ and changing measure back to $dr$ costs $O(R^3)$ in the squared integral. This proves (1).

Consequently if the selected lengths in $[R,2R]$ all have their intervals of some fixed radius $\delta>0$ contained in a set of length $o(R)$, then there are $o(R^2)$ selected vectors, with multiplicity of lengths included. Integrate the count with $D=\delta$ over that set and use Cauchy–Schwarz. No uniform bound on exceptional individual shells is required.

### 2. Finding the times

Fix a direction $\phi$ with ergodic flow, and use a countable dense set in its continuous spectral subspace. Write $V$ for this flow's Koopman operators. For every positive integer $j$, exclude lengths $L$ whenever some correlation
$$
|\langle V^{kQL}f,g\rangle|>1/j,\qquad 1\le k\le j,
$$
for $f,g$ among the first $j$ tests. Here $Q$ is the factorial of the covering degree, or one downstairs. These excluded lengths have a fixed positive thickening of density zero, since each correlation is uniformly continuous and its mean square over $[0,T]$ tends to zero by Wiener's lemma for atomless measures. Use threshold $1/(2j)$ for the thickening. By (1) we remove $o_j(R^2)$ vectors.

Around each remaining vector angle put an interval of radius $\epsilon_j R^{-2}$, where $\epsilon_j$ tends to zero and is small enough for disjointness. For fixed $j$ and fixed arc $I$, these intervals cover at least $c'\epsilon_j |I|$ in $I$ at every sufficiently large dyadic scale, using the middle half of $I$. Hence their limsup has full measure, by applying the density theorem to its complement (the limsup has at least this same lower fraction in every arc). Intersect over $j$. Almost every $\theta$ admits vectors $w_j$ with $L_j=|w_j|\to\infty$ and $L_j^2|\theta-\arg w_j|\to0$ such that, writing $t_j=QL_j$,
$$
V^{kt_j}\longrightarrow0\quad\text{weakly on the continuous subspace for each fixed }k\ne0. \tag{2}
$$
Negative $k$ follow by adjoints. The pair statement follows by Fubini. One may choose measurable dense tests by projecting a fixed dense sequence onto the continuous subspace. Indeed the atomic part of a spectral measure is obtained by the measurable test $\mu(\{s\})>0$ on its frequency variable, and the projected matrix coefficients follow by polarization.

### 3. Detecting singularity with all fixed multiples

Take $\theta$ uniquely ergodic, as holds almost everywhere by Kerckhoff–Masur–Smillie, and denote its operators by $U$. Cut the cylinder for $w_j$ along the levels of all branch values in its interior. If there are at most $m$ such values, the widest subcylinder has width at least $a/((m+1)L_j)$. Over this subcylinder every lift returns after $Q$ circuits. Let $B_j$ be the preimage of its central half. These sets have area fractions at least a fixed $\rho>0$. The transverse displacement at every fixed multiple $kt_j$ is $o(1/L_j)$ and the longitudinal error is $o(1)$, so on $B_j$ the iterates approach the identity uniformly for each such multiple. Also $B_j$ are asymptotically invariant under every fixed flow time, by the ratio of transverse displacement to width. Hence along a subsequence $1_{B_j}\to b$ weak-star for a constant $b\ge\rho$, by ergodicity.

For every $f\in L^2$ and fixed integer $N\ge1$,
$$
\liminf_j\left\|N^{-1}\sum_{k=1}^N U^{kt_j} f\right\|_2^2\ge b\|f\|_2^2 . \tag{3}
$$
For continuous $f$ restrict the norm to $B_j$, and then use density and contraction for general $f$. In particular no nonzero $f$ can have absolutely continuous spectral measure, since its off-diagonal correlations vanish at infinity and the left side would equal $\|f\|_2^2/N$. Restricting by spectral projections rules out even an absolutely continuous component.

If the two continuous types overlapped, the spectral theorem would give nonzero continuous-subspace vectors $f,g$ for $U,V$ with the same spectral measure (take a common finite submeasure of two vector measures and apply the square roots of the Radon–Nikodym derivatives). The squared norms of their averages would agree, but (2) gives limit $\|g\|_2^2/N$ for $g$, contradicting (3) for $N>1/\rho$. This works even for very small cylinders. Common nonzero eigenfrequencies are excluded for a.e. pair by Chaika–Forni, Theorem 1.3, applied for fixed first direction to its countably many nonzero eigenfrequencies, then Fubini. We obtain mutual singularity modulo constants.

Both marginals of any invariant probability must be area by unique ergodicity. The corresponding joining operator intertwines the flows and therefore their spectral projections. Mutual singularity makes it zero on mean-zero vectors. This proves the product-area assertion.

### 4. Scope of the spectral statement

The conclusion concerns both directional spectra, as suggested by the disjointness context of Question 1.5 of Chaika–Forni. For the posted question concerning **product observables**, all tensors with a pure-point factor have singular spectrum, since their measures are countable sums of translates of singular measures. The claim extends to their closed span by separability and spectral projection. It includes all observables for an ordinary flat torus. For two continuous factors the spectral measure of a simple tensor is a convolution, which mutual singularity need not make singular relative to Lebesgue measure. I leave that term and the extension to arbitrary surfaces open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015832/)

[Official PC-015832](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/791.json) · [Chaika and Forni, Question 1.5 and Theorem 1.3](https://arxiv.org/pdf/2003.00890) · [Chaika and Hubert](https://arxiv.org/pdf/1510.05955) · [Burrin, Nevo, Rühr and Weiss, §§2–5](https://arxiv.org/pdf/1905.01493) · [Smillie and Weiss](https://www.math.tau.ac.il/~barakw/papers/nst.pdf)

## Prior work on this problem

Chaika and Hubert obtain disjointness with a typical-surface quantifier, and note the torus cover case. Chaika and Forni exclude common eigenvalues for almost every pair on every fixed surface. I use the Eisenstein estimates of Burrin, Nevo, Rühr and Weiss to handle arbitrary fixed lattice surfaces without averaging their shapes. The simultaneous-multiples argument also treats common continuous spectrum. No matching Commons submission was found.
