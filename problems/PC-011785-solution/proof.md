# Ambient extension for a landing filament at a bounded address

## Statement and organization

The answer is **yes**. We prove it for the given $`\theta`$, allowing the quasiconformal conjugacy at infinity to select its target continuum. A possible choice of ambient orientation is the one of $`\theta_0`$.

We use [Benini and Rempe](https://arxiv.org/pdf/1711.10780), abbreviated BR, for the address theory, in particular Theorem 2.5, Section 4 and Proposition 6.5. We use the following form of [Oversteegen and Tymchatyn, Theorem 7.2](https://arxiv.org/pdf/0811.0364). An isotopy of a nondegenerate continuum in the sphere starting with its inclusion extends ambiently. For the passage from a plane formulation, around each parameter time choose a point omitted by all the images for a short time interval. Use compactness to subdivide and compose the resulting extensions. All our continua are proper subsets of the sphere. When the given motion fixes infinity, the ambient extensions fix it too.

First we give the topological lemma for changing the address. We then construct a convenient disjoint-type model $`h`$ and an ambient identification from it to $`f`$. Finally we pass from this model to $`g`$, keeping track of the prescribed map on escaping points.

## 1. Compactly supported gluing

**Lemma.** Let $`K,K'`$ be closed unbounded subsets of a plane, each connected after adjoining infinity and with connected plane complement. Let $`C:N\to N'`$ be an orientation-preserving quasiconformal homeomorphism of open neighborhoods of the finite sets (meaning the parts in the plane) with $`C(K)=K'`$. Suppose the restriction is the identity off a compact set and proper as a map $`K\to K'`$. Then $`C|_K`$ extends to a compactly supported homeomorphism of the plane.

Local quasiconformality on compact subsets of the neighborhoods suffices. We can also work in an open topological disk in place of the plane, using a conformal map to a round disk and a smooth proper diffeomorphism of that disk onto the plane. Compactness and the point at infinity in the lemma are then relative to the open disk.

### Two local estimates

We use the curvature $`-1`$ hyperbolic metric on simply connected proper complementary domains. Its density is between constant multiples of the reciprocal of distance to the boundary, by Koebe's theorem. In particular, points at bounded hyperbolic distance are at Euclidean distance at most a constant times the boundary distance of either point (integrate the distance-to-boundary bound). Conversely short segments relative to boundary distance have bounded hyperbolic length.

Near a compact part of $`K`$, points $`z,w`$ with $`|z-w|\le\eta\operatorname{dist}(z,K)`$ for sufficiently small fixed $`\eta>0`$ have images within half the distance from $`Cz`$ to $`K'`$ of each other. This follows by local quasisymmetry, comparing to the inverse image of a nearest point of $`K'`$. These nearest points and their inverse images are in the corresponding charts by compactness. All such estimates also hold for the inverse.

There is another estimate where the restriction is the identity. On a compact portion of an open overlap where $`K=K'`$ and $`C`$ fixes $`K`$, for $`z`$ approaching $`K`$, there is a path from $`z`$ to $`Cz`$ in the complement, within $`O(\delta)`$ of $`z`$, of length $`O(\delta)`$ and clearance at least $`c\delta`$ from $`K`$, where $`\delta=\operatorname{dist}(z,K)`$. Here the constants can depend on the compact portion.

To prove this take any sequence $`z_i`$ with $`\delta_i\to0`$ and rescale both planes at a nearest point $`p_i`$ by $`1/\delta_i`$. The rescaled maps fix zero and a point of the unit circle, since connectedness after adjoining infinity forces $`K`$ to meet that circle in rescaled coordinates. On disks with radii tending to infinity they have locally uniform quasiconformal distortion bound, with one common bound on the original compact patch. By quasiconformal compactness a subsequence converges locally uniformly to an orientation-preserving quasiconformal plane homeomorphism $`C_*`$. Equivalently use local quasisymmetry on the expanding disks and on the expanding inverse disks, normalized at the two fixed points, and take subsequences for both maps. Pass also to a local closed-set limit $`K_*`$ by taking the distance functions. Then $`C_*`$ fixes $`K_*`$ pointwise. The rescaled $`z_i`$ converge on a subsequence to $`z_*`$ at distance one from $`K_*`$. If $`C_* z_*\ne z_*`$, [Brown and Kister's invariance theorem, as stated in Hirsch](https://www.math.uh.edu/~hjm/pdf26%284%29/09hirsch.pdf) gives a path between them in the same component of the complement of the fixed point set. Take it polygonal. If they coincide take the constant path. This gives a compact path of positive clearance from $`K_*`$, and short endpoint adjustments give the asserted estimates along the subsequence. Choosing a sequence violating successively larger constants proves uniformity by contradiction.

### Complementary domains and a coarse equivalence

Take $`R`$ large so that outside $`B_R`$ the closed sets agree and the restriction there is the identity. In a much larger round disk $`B_M`$, consider

```math
 U=B_M\setminus K,\qquad U'=B_M\setminus K'.
```

Each component is simply connected. Indeed the removed set together with the closed exterior is connected on the sphere. We will use hyperbolic distances component by component, taking the distance between components to be infinite.

Define a possibly discontinuous map $`P:U\to U'`$. Outside radius $`2R`$ use the identity. Inside that radius in a sufficiently small fixed neighborhood of $`K`$ use $`C`$. On the remaining compactly contained part of the plane complement use one fixed point of the target complement. Specifically, use the chart for $`|z|\le2R`$ and $`\operatorname{dist}(z,K)<\epsilon`$, with its closure in $`N`$. Define $`Q`$ in reverse in the same manner with $`C^{-1}`$. The choices on bounded regions are independent of $`M`$ and have bounded image. For large enough $`M`$, the maps have the following properties with fixed constants $`b>0`$, $`A<\infty`$.

1. Two points at distance at most $`b`$ have images at distance at most $`A`$, in either direction.
2. $`QP`$ and $`PQ`$ move points by at most $`A`$.

Here are details concerning the cuts and the possibly many complementary components. At large radii, say beyond $`3R`$, sufficiently short hyperbolic steps remain in the identity region. Distances to the two boundaries there are comparable since the changed pieces lie in $`B_R`$, the outer boundary is common and each closed set meets $`B_R`$. This gives (1) there, and (2) is automatic. In a bounded region approaching the closed sets, take $`b`$ small enough that the Euclidean step meets the first local estimate. If both points use the same chart, including the identity chart, this proves (1). At a change of chart near radius $`2R`$, use the second local estimate to change between $`C`$ and the identity at the same point. The short paths stay inside the large disk. The same argument proves (2), since near the closed sets the compositions either cancel or make just such a change. These estimates are uniform, taking a small fixed collar of the seam inside the region of agreement.

All residual comparisons involve points in fixed compact subsets of the respective full plane complements. In fact away from the closed sets in a bounded region the maps take values in compact subsets of the complements, and sufficiently short hyperbolic steps there stay away from the closed sets. These compact sets can be joined within a bounded region of their respective complements with uniformly bounded hyperbolic costs for all sufficiently large $`M`$. Cover each by finitely many small disks with closure in the plane complement, and connect their centers by finitely many compact paths using connectedness of that complement. This explains the order of choices of constants and $`M`$, and proves both properties even when $`U`$ has infinitely many components.

Chaining short steps shows that components correspond bijectively and the maps between paired components are quasi-isometries with uniform constants. Indeed they are coarsely Lipschitz by (1), and (2) gives the reverse bounds and coarse surjectivity.

### Replacing by homeomorphisms

We record the uniform argument for this last operation. By Riemann maps the paired components are copies of the hyperbolic plane. A quasi-isometry induces a homeomorphism of the ideal circles and carries each complete geodesic within bounded Hausdorff distance of the corresponding geodesic, with bound depending only on the quasi-isometry constants. These are the hyperbolic boundary and quasigeodesic stability facts used, for example, in [Xie, Section 2 and proof of Theorem 1.1](https://arxiv.org/pdf/0711.1681). Normalize by isometries in the upper half-plane so the induced map fixes infinity and is increasing on the real axis, say $`q`$. A homeomorphism at uniformly bounded distance from the quasi-isometry is

```math
 x+iy\longmapsto
 \frac{q(x+y)+q(x-y)}2+i\frac{q(x+y)-q(x-y)}2 .
 \tag{1}
```

Indeed this just transforms ordered pairs of distinct real endpoints. The input is within a universal distance of all sides of the ideal triangle on $`x-y,x+y,\infty`$, and the output has the same property in the image triangle. The quasi-isometry value is also within uniformly bounded distance of all three image sides, by stability. These common bounded neighborhoods have uniformly bounded diameter by isometry to one fixed ideal triangle.

Make this replacement on every component. At a point approaching $`K`$ or the outer boundary, $`P`$ approaches the prescribed boundary value and its target boundary distance tends to zero. The uniform bound on hyperbolic movement implies that the replacement has the very same limits, even along different components. Thus we have a continuous bijection of the closed disk after including $`C|_K`$ and the identity on the outer circle, hence a homeomorphism. Extend by identity. This proves the lemma.

## 2. An auxiliary scalar model

Write $`r`$ for the radius of $`D`$, $`H=\{\Re v>\log r\}`$ and $`l`$ for a logarithm on $`W_0`$. For each fundamental domain $`F`$, let $`p_F:H\to\mathbb C`$ be the univalent inverse lift satisfying

```math
 f(p_F(v))=e^v,\qquad p_F(l\zeta)=(f|_F)^{-1}\zeta .
```

These are the logarithmic tracts over the disk exterior. In particular the cylindrical derivative bound in the question gives $`|p_F'/p_F|\le1/2`$. For $`\Re v`$ sufficiently large the values lie in $`W_0`$, uniformly in $`F`$, since they avoid the slit and $`f`$ is bounded on any fixed compact disk.

Take $`h=e^{-K}f`$ for a sufficiently large positive constant $`K`$. We use $`K`$ henceforth only for this constant. Take $`h(\overline D)\subset D`$, $`S(h)\subset D`$, and $`p_F(H+K)\subset W_0`$ outside a disk strictly larger than $`D`$. The inverse lifts in logarithmic coordinates for $`h`$ are

```math
 L_F(v)=l(p_F(v+K)),\qquad L_F:H\to H,\qquad |L_F'|\le 1/2.
 \tag{2}
```

They designate the fundamental domains of $`h`$ using the same slit. One must take the translate of the logarithm in (2), as a slit need not be radial. We use the Julia component $`Y`$ of $`h`$ with the resulting sequence of branches $`L_{F_j}`$, its shifts $`Y_j=h^jY`$, and its unique bounded-orbit point $`a`$. By BR, Theorem 2.5, Remark 4.15 and Proposition 6.5(d), the components are closed connected and unbounded in the plane, $`Y=G(h)\cup\{a\}`$ at this address, and $`h:Y_j\to Y_{j+1}`$ is bijective with the indicated inverse. Here and below we adjoin infinity when taking a compact continuum.

We will use uniform escape at high modulus. For every $`M`$, all points of all $`Y_j`$ of sufficiently large modulus have **every** forward iterate outside $`B_M`$, and their iterates tend uniformly to infinity. This follows from BR, Theorem 2.5(d) for the finite alphabet, with the finitely many initial iterates handled by properness. Indeed a bounded part of $`J(h)`$ is compactly in $`W_0`$, since the slit avoids the tracts, and has bounded inverse images under the finitely many chosen branches. In particular each fixed forward iterate tends to infinity with the input, uniformly in the shift. Throughout, a high point means a point of sufficiently large modulus, or of sufficiently large real part in logarithmic coordinates.

### Lifts of long inverse branches

For $`n\ge1`$ let $`B_n:H\to\mathbb C`$ be the lift of $`f^{-n}`$ normalized by the tail in the question,

```math
 B_n(l\zeta)=(f^n|_{\tau_n(s)})^{-1}\zeta .
```

Put $`B_0(v)=e^v`$. The lifts exist by covering theory, since the disk contains the singular values of each iterate. They are univalent for $`n\ge1`$, since $`f^{n-1}B_n=p_{F_{n-1}}`$ is already univalent. For $`\Re u`$ above a fixed threshold independent of $`n`$,

```math
 B_{n+1}(u)=B_n(l p_{F_n}(u)).
 \tag{3}
```

To see this, start on $`u=l\zeta`$ with $`\zeta`$ sufficiently far out in the slit domain so $`p_{F_n}(u)`$ is in the unbounded part of $`F_n`$. The unbounded part of the next tail lies in the preceding tail (BR, Definition 4.1 and the observation following it). Hence the equality holds there, and extends by analytic continuation over the right half-plane where the right side is defined. Choose $`K`$ to exceed the needed shift.

Landing gives $`B_n\to z_0`$ locally uniformly on all of $`H`$ in the spherical metric. Indeed the maps omit $`P(f)`$ by forward invariance, so form a normal family, and the landing condition determines the limit on $`l(W_0)`$. Here $`P(f)`$ has at least two points. Otherwise the empty case would give a covering of the plane, and in the singleton case $`\{p\}`$ we have $`f(p)=p`$ and the connected cover of the punctured plane by $`\mathbb C\setminus f^{-1}(p)`$ has nontrivial fundamental group. It is then a finite cover, forcing $`f`$ to be a polynomial (the punctured-plane cover is a power map up to conformal equivalence).

### The first isotopy

On $`Y`$, join the inclusion to successive embeddings
$`E_n(y)=B_n(l h^n y)`$ by the paths

```math
 E_{n,t}(y)=B_{n+1}\big(l h^{n+1}y+(1-t)K\big),
 \qquad 0\le t\le1.
 \tag{4}
```

The endpoints are $`E_n,E_{n+1}`$ by (2) and (3). All fix infinity. These are embeddings, jointly continuous also there for fixed $`n`$ by properness along the finite itinerary and $`f^{n+1}B_{n+1}(v)=e^v`$.

Here are details of convergence at the accumulating time. Put $`u_j=l h^j y`$, so $`u_j=L_{F_j}(u_{j+1})`$. Starting with $`v_{n+1}=u_{n+1}+(1-t)K`$, pull back by

```math
 v_j=l p_{F_j}(v_{j+1}).
 \tag{5}
```

As long as the inputs $`u_{j+1}`$ are above a sufficiently high real-part threshold, $`|v_j-u_j|\le K`$ by induction using (2) and the derivative bound on the shifted half-plane. All $`v_j`$ so obtained stay a fixed positive distance from $`\partial H`$. By (3), (4) is $`B_j(v_j)`$ at each such step. At any fixed lower index of a high tail the pullbacks converge uniformly as the upper index tends to infinity, independently of $`t`$, since differences contract by $`1/2`$ per step.

Away from $`a`$, high tails start locally uniformly by escape and the uniform property above. This proves local convergence to a continuous limit $`E`$, also at infinity, since for high $`y`$ the result is $`\exp(v_0)`$ with $`|v_0-u_0|\le K`$. For $`y_i\to a`$, $`n_i\to\infty`$ choose the last index $`j\le n_i+1`$ with $`\Re u_j`$ below the threshold, taken strictly above the entire bounded orbit of $`a`$. This last index tends to infinity by continuity of each fixed iterate. The corresponding $`u_j`$ stay in a compact subset of $`H`$, and so do the $`v_j`$ by the estimates just proved, including the case where the last index is the starting index of the pullback. Hence $`B_j(v_j)\to z_0`$. This proves joint continuity at the accumulating time with $`E(a)=z_0`$.

### Identification and conjugacy high up

For $`y\ne a,\infty`$, the limiting $`v_j`$ on its high tail satisfy (5) and $`|v_j-u_j|\le K`$. Thus $`E(y)=B_j(v_j)`$ on the tail, $`f^j E(y)=e^{v_j}\to\infty`$, and $`v_j=l(e^{v_j})`$. Also $`e^{v_j}\in F_j`$ in the unbounded part for large $`j`$. To justify the last qualification, the preimage in a fixed branch of the sufficiently far end of a slit exterior lies outside any fixed disk, and in the unbounded component. A slit to infinity is proper, so its bounded initial portion can only produce bounded excursions when cutting by a fixed circle. Equivalently, beyond the last meeting with that circle the remaining slit runs to infinity, and all sufficiently high points of the original slit domain belong to the same component outside the circle. Only finitely many branches are used. Definition 4.1 of BR now gives $`E(y)\in G_s(f)`$.

Conversely for $`z\in G_s(f)`$, set $`v_j=l f^j z`$ for all sufficiently large $`j`$. These satisfy (5) there, with $`B_j(v_j)=z`$. Starting at a remote index with $`u=v`$, pull back by (2). The same contraction argument gives limits $`u_j=L_{F_j}(u_{j+1})`$ within $`K`$ of $`v_j`$ on the high tail. Continue with (2) down to index zero. These are the logarithms of the itinerary of a point in $`Y`$, since each inverse step uses its designated fundamental domain. Bounded differences on the tail give uniqueness by contraction, both in (2) and in (5). Consequently this point maps to $`z`$ and is its sole preimage. The two prescribed endpoint values are distinct from the escaping images. Thus $`E`$ is a homeomorphism of compacta. Concatenating (4) on intervals accumulating at 1 and applying the planar-continuum isotopy theorem gives an ambient identification, with inverse also ambient.

We need a quasiconformal version of the same identification only at high points. Here are details to ensure that the branch choices agree. On the union of all shifted components, restrict to points all of whose iterates are sufficiently high. In (5) replace $`p_{F_j}(v_{j+1})`$ by

```math
 p_{F_j}(v_{j+1}+K-\alpha),\qquad |\alpha|<2K.
```

For each shifted component use its shifted symbols. The contraction proof works with displacement bound $`2K`$ and gives a holomorphic motion $`y\mapsto e^{v_0(\alpha)}`$, by locally uniform convergence. At $`\alpha=0`$ this is the inclusion. It is injective for each parameter. Equal outputs give equal forward orbits under $`e^{\alpha}h`$, and the logarithms $`v_j`$ are taken with the same branch $`l`$. At each index the inverse lifts $`p_F`$ for distinct labels have distinct values at the same argument by uniqueness of lifting. Hence the sequences of labels agree. Bounded differences of the original logarithmic orbits now give equality by (2). The same uniqueness deals with coinciding shifted components.

By the [holomorphic-motion lemma, Rempe, Proposition 2.13](https://arxiv.org/pdf/math/0605058), at $`\alpha=K`$ this extends to a quasiconformal plane map $`E_*`$. On the high set it conjugates $`h`$ to $`f`$, and it agrees with $`E`$ on the high part of $`Y`$. We choose the high threshold throughout so that the resulting $`f`$-orbits there lie in the set of conjugacy of $`\theta_0`$.

## 3. Realizing the specified matching of disjoint-type components

Set $`\psi=\theta_0 E_*`$. On all sufficiently high points of $`Y_j`$, uniformly in $`j`$, we have $`g\psi=\psi h`$ and the images escape. The question gives the target component $`Y'`$ of $`g`$ with bounded-orbit point $`a'=y_0`$. On the high part of $`Y`$, $`\psi`$ takes its values in $`Y'`$. Set $`Y'_j=g^jY'`$.

Choose an absorbing Jordan domain $`D'`$ for $`g`$ containing the singular set with $`g(\overline{D'})\subset D'`$, as in [Rempe-Gillen, Propositions 3.1–3.2](https://arxiv.org/pdf/1610.06278). One can use smooth boundary by a small approximation. Take coordinates translated by a point of $`D'`$ on this target plane, so that the logarithm is at an interior center, conjugating $`g`$ by the translation. In these coordinates let $`H'=\exp^{-1}(\mathbb C\setminus\overline{D'})`$, and choose a logarithm $`l'`$ on a slit exterior containing the tracts, in the usual disjoint-type construction. The specific choice of coordinates here is immaterial. The part of the target Julia set in a bounded disk is compact in the slit exterior. The inverse branches in logarithmic coordinates are univalent maps

```math
 M_j:H'\to H',\qquad
 l' z=M_j(l' g z)\quad(z\in Y'_j).
```

In particular the exponential is one-to-one on each image tract and $`g:Y'_j\to Y'_{j+1}`$ is bijective. These are the disjoint-type logarithmic branches (BR, Remark 4.15 and Rempe-Gillen, Section 3). Only finitely many $`M_j`$ occur. Indeed $`l'g^j a'`$ and $`l'g^{j+1}a'`$ stay in compact subsets, so only finitely many inverse lifts can join these pairs, by local finiteness of tracts and uniqueness of local inverses. For the latter argument, an infinite sequence of distinct branches with convergent inputs and outputs in the interior would give the same local branch there, hence the same branch globally. The compositions $`M^{(n)}=M_0\circ\cdots\circ M_{n-1}`$ contract the hyperbolic metric of $`H'`$ exponentially by [Rempe-Gillen, Proposition 3.7](https://arxiv.org/pdf/1610.06278). In particular they send every fixed compact subset to sets tending to $`l'a'`$, by comparison with the bounded lifted orbit.

Modify $`\psi`$ inside a large disk to a quasiconformal plane homeomorphism $`\psi_*`$ carrying $`D`$ onto $`D'`$ and the origin to the target origin. This is the elementary quasiconformal annulus interpolation, or equivalently compose $`\psi`$ with a compactly supported quasiconformal change of the image quasidisk to the smooth disk and adjust the center inside. For instance, a quasiconformal parametrization of the quasidisk extends to the plane and can be cut off outside a larger disk by quasiconformal interpolation (see [Rempe, Section 2](https://arxiv.org/pdf/math/0605058)). A lift $`T`$ on the logarithm plane is a quasiconformal homeomorphism mapping $`H`$ onto $`H'`$ with

```math
 T(v+2\pi i)=T(v)+\sigma 2\pi i,\qquad \sigma=\pm1.
```

We use that $`T`$ and its inverse are uniformly continuous. This follows from plane quasisymmetry by comparison to the fixed translation of length $`2\pi`$.

### Connected sets above fixed cutoffs

We detail a consequence of BR, Theorem 2.5. Given any large $`D_0`$ (a number), for each $`Y_j`$ there is a closed connected unbounded subset $`Q_j`$ with every iterate above modulus $`D_0`$ and with one point of modulus at most $`D_1`$, where $`D_1`$ is independent of $`j`$. Also every sufficiently high point $`x\in Y_j`$ admits a closed connected unbounded subset $`X\subset Y_j`$ with all iterates above $`D_0`$ and some $`x'\in X`$ satisfying

```math
 |l x-l x'|\le 5\pi.
 \tag{6}
```

Here and below the cutoff and the anchor bound may be increased.

To check this, enlarge the initial disk for **$`h`$** to radius greater than $`D_0`$, using the tail of the slit from its last exit. Far out the two slit logarithms agree after normalization. Every old fundamental-domain inverse restricts over that common far end to a unique enlarged-domain inverse, by continuation of its logarithmic lift. Thus for all sufficiently high points, whose entire orbits are high by uniform escape, the enlarged addresses use one fixed finite alphabet and the unbounded parts of these domains. For the latter assertion, choose a circle beyond which the inverse values are outside the enlarged disk, and use the far-end observation after (5). Apply BR, Theorem 2.5(c) for the anchor bound, and (a) with Definition 2.2 for (6), taking the enlarging radius fixed and the input sufficiently high. The relative distance bound there is $`4\pi`$ and we allow slack.

For precision, the connected sets obtained in the enlarged construction really belong to the old component. All their points stay in the exterior of the original absorbing disk, hence in $`J(h)`$. At each iterate they are connected and have a single old symbol, and remain unbounded. Indeed, if the next image were bounded, compactness in the original slit and the single inverse branch would bound the preceding one. Comparing at arbitrarily high next values therefore identifies that old symbol with the one used to choose the enlarged symbol. This also avoids a radial assumption on the slit. For (6) the two points used for the comparison are far out so their relative logarithmic differences are unchanged.

Choose $`D_0`$ large enough for the conjugacy, escape and agreement with $`\psi_*`$ throughout the sets $`Q_j`$. We may and do take a connected closed unbounded subset $`X_0\subset Y`$ all of whose iterates have modulus bigger than $`D_1`$, by the same construction. Each $`h^j X_0`$ is closed and unbounded by properness on the component and is contained in $`Q_j`$ by nesting (BR, Theorem 2.5(b)), since it misses the anchor of $`Q_j`$. Its $`\psi`$-image lies in $`Y'_j`$ by the initial matching and conjugacy. Hence by connectedness $`\psi(Q_j)\subset Y'_j`$. We obtain integers $`k_j`$ with

```math
 T_j=T+2\pi i k_j,\qquad T_j(l z)=l'\psi(z)\quad(z\in Q_j).
 \tag{7}
```

There are only finitely many such integers by evaluation at the uniformly bounded anchors. This argument does not require the set of all high points to be connected.

### Agreement on every sufficiently high point

Define two quasiconformal embeddings of $`H`$ into $`H'`$,

```math
 A_j=T_j L_{F_j},\qquad B'_j=M_j T_{j+1}.
```

Their orientations agree, and there are only finitely many pairs. We claim

```math
 A_j(w)=B'_j(w),\qquad w=l h y,\quad y\in Y_j
 \text{ sufficiently high, uniformly in } j .
 \tag{8}
```

First find a nearby point of agreement. Apply (6) to $`h^2y`$ at a larger cutoff so large that the first and second inverse images of points above it have modulus greater than $`D_1`$. This is possible by compactness of the images of the disk of radius $`D_1`$ under $`h,h^2`$. Pull the resulting set $`X`$ back in the prescribed components by one and by two steps. These closed connected unbounded sets lie in $`Q_{j+1}`$ and $`Q_j`$, respectively, by the same nesting argument. Thus $`w'=L_{F_{j+1}}(l x')`$ satisfies $`A_j(w')=B'_j(w')`$ by (7) and conjugacy. Moreover

```math
 |w-w'|=o(1)\qquad (|y|\to\infty)
 \tag{9}
```

uniformly. In fact each $`L_F`$ is univalent on $`H`$ and its image is disjoint from its $`2\pi i`$ translate. Koebe's quarter theorem bounds $`|L_F'(v)|`$ by $`8\pi/(\Re v-\log r)`$. Use this on the bounded segment supplied by (6), with both real parts tending to infinity.

Now $`(B'_j)^{-1} A_j(w)`$ is defined and equals $`w'+o(1)`$. Here is the distortion detail. Both charts agree at $`w'`$, which is in the logarithm of $`hQ_j`$ and is in a connected unbounded set of agreement, namely the first pullback just constructed in logarithmic coordinates. Take a second point of that set at distance one from $`w'`$. On fixed-radius disks around $`w'`$ (available since $`\Re w'\to\infty`$), both charts have uniform quasiconformal constant. Normalizing at the common center and the common second value, local quasisymmetry bounds the image of a vanishing displacement by $`o(1)`$ in normalized units, and the image of the radius-two disk contains a fixed-radius disk about the center. Inverse quasisymmetry gives the assertion. In particular this argument compares the two chart scales, which need not be comparable just from equality at a single point.

Write $`w''=(B'_j)^{-1} A_j(w)`$. By conjugacy at $`y`$ and the defining inverse relation of $`M_j`$,

```math
 \exp T_{j+1}(w'')=g(\exp A_j(w))
 =\psi(hy)=\exp T_{j+1}(w).
```

The two lifted values differ by $`o(1)`$ by (9) and uniform continuity of $`T`$. Their difference is a deck translation, hence zero. This proves (8).

### Compact changes and the second isotopy

Put $`I_n=\exp\circ M^{(n)}`$ with $`I_0=\exp`$. For $`n\ge1`$ these are univalent on $`H'`$. Consider

```math
 Z_n(y)=I_n\big(T_n(l h^n y)\big),\qquad Z_n(\infty)=\infty .
 \tag{10}
```

Here $`Z_0=\psi_*|_Y`$, and every map is an embedding. Continuity at infinity follows also by applying $`g^n`$ and using properness along the specified itinerary. We now realize the changes between successive embeddings by isotopies of shrinking support.

For each occurring pair $`(A,B')=(A_j,B'_j)`$, let

```math
 S=\overline{\bigcup_{j:\,(A_j,B'_j)=(A,B')} l Y_{j+1}}\ \subset H .
```

The closure lies in $`l J(h)`$, since the bounded-modulus slices of $`J(h)`$ are compact in the slit exterior. Moreover a sequence escaping compact subsets of $`H`$ in $`S`$ has real part tending to infinity. The set $`S`$ is connected after adjoining infinity, being the closure of a union of continua sharing that point. Its complement in $`H`$ is connected. In fact the lifted Fatou set in $`H`$ is connected and dense there. Removing the closed disk strictly inside the connected Fatou set leaves it connected, since paths can detour through a collar of the circle. The collar also supplies a loop of winding one, so that the logarithmic lift is connected. Density follows from the empty interior of the Julia set. Any intermediate set between this connected dense subset and $`H`$ is connected.

The closed sets $`A(S),B'(S)`$ share these properties in $`H'`$. Indeed on $`S`$ both charts take sequences tending to infinity to sequences tending to infinity in real part, by the inverse relations for the entire maps and properness of $`\psi_*`$. Thus the images are closed, and nonseparation in their open chart implies nonseparation in $`H'`$. To see the latter, a point outside the chart can follow a path toward its interior up to first contact with its boundary, then enter the chart in a small disk disjoint from the closed set. By (8), $`B' A^{-1}`$ on $`A(S)`$ is the identity off a compact subset of $`H'`$. In fact high $`w=l h y`$ force high $`y`$ since $`h`$ is bounded on compact disks, and the remaining bounded slices are compact. The agreement extends to the closure by continuity.

Apply the lemma of Section 1 with chart $`B' A^{-1}`$. We obtain a compactly supported ambient homeomorphism in $`H'`$ realizing the change on $`A(S)`$. Join it to the identity by the Alexander trick on a disk containing its support. There are only finitely many pairs, so all these motions are supported in a common compact subset $`P\Subset H'`$. For $`n\ge1`$, conjugate the appropriate motion by $`I_n`$ and extend by identity outside its chart. This joins $`Z_n`$ to $`Z_{n+1}`$ since their expressions on the inputs $`w=l h^{n+1}y`$ are $`I_n A_n(w)`$ and $`I_n B'_n(w)`$. The supports $`I_n(P)`$ tend to $`a'`$ by hyperbolic contraction.

At $`n=0`$ apply the lemma directly in the physical plane to the charts $`\exp A_0`$ and $`\exp B'_0`$. Both are injective on $`H`$. For the first, $`T_0`$ respects deck translations up to sign, and $`\exp L_{F_0}`$ is injective. For the second the image of $`M_0`$ is a logarithmic tract. Properness on $`S`$, nonseparation and high agreement follow just as above. This provides the initial compactly supported motion without projecting a general isotopy through a noninjective exponential.

For each $`y\ne a,\infty`$ and all sufficiently large $`n`$, (8) applies to $`h^j y`$ for every $`j\ge n`$. The logarithms $`T_j(l h^j y)`$ therefore obey exactly the inverse relations of the target itinerary. Their exponentials are in $`Y'_j`$ by the disjoint-type coding, and $`Z_n(y)\in Y'`$. Moreover

```math
 g^n Z_n(y)=\psi(h^n y)=\theta_0(f^n E(y)).
```

The second equality follows from (5) and the high holomorphic motion. By the definition of $`\theta`$ in the question, $`\theta E(y)`$ has the same forward image. Since $`g^n`$ is one-to-one on $`Y'`$, this identifies $`Z_n(y)=\theta E(y)`$. This comparison only uses the specified homeomorphism and its eventual forward images, so there is no dependence on a change of the target slit. At $`a`$ the arguments of $`I_n`$ in (10) remain compact by boundedness of the orbit and finiteness of the shifts, hence $`Z_n(a)\to a'`$.

Concatenate on intervals accumulating at 1. The supports of all stages after $`n`$ lie in a ball about $`a'`$ of radius tending to zero, so concatenation converges uniformly, including during each motion. Its endpoint is the prescribed homeomorphism $`\theta E`$. This is an isotopy starting at the restriction of $`\psi_*`$, and the planar-continuum theorem gives an ambient extension (first precompose the parametrization by the inverse initial identification). Composing with the ambient inverse of $`E`$ proves the assertion. All extensions fix infinity, as required for the plane.

## Checks

The [finite diagnostics](check.py) use $`f(z)=\exp(z-2)`$, $`h=e^{-12}f`$, a disk of radius 4 and negative-real slit. Here $`p_m(v)=v+2+2\pi i m`$. They check the matching of lifts across the interpolations, bounds on intervening displacements, and cancellation of a nonzero translation in a lift of reflection, which changes the itinerary. For this example the repeated logarithms in the full inverse lift are taken by continuation on $`\Re z>3`$, where $`2+\log |z|>3`$. The tests also check (1) and its inverse for rational data. These finite examples play no role in passing to arbitrary continua.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
