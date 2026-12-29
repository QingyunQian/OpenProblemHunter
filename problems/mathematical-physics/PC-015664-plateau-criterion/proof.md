# A finite-disk criterion for the foliated minimal Plateau problem

We give a necessary and sufficient geometric criterion on $h$. It involves estimates on finite families of compact polynomial parametrizations, with mean-curvature errors tending to zero. It requires neither a priori existence of any complete minimal surface nor a test that the approximants fill the unit bundle. Coverage and conjugacy will follow from the estimates. The criterion is infinite. It does not supply a sharp numerical pinching interval.

We use the oriented version on the universal cover as in the question. We specify as well the embedded, paired-orientation and deck-equivariant variants. For background see the [round-circle problem for the Gauss foliation](https://doi.org/10.5802/jep.309) and [Lowe, Theorem 1.2](https://arxiv.org/abs/2008.08651) for a deformation theorem and the immersed-plane convention.

## 1. Fixed measurement conventions

Write $Y=\widetilde X$ with metric $h$, $U=T^1_hY$, and identify $Y$ with $\mathbb R^3$ by one exponential chart. Fix a smooth global oriented orthonormal frame, so a unit vector is represented by an element of $S^2$. Use the sum of base distance and Euclidean normal distance on $U$ for testing maps. Use any compatible metric $d_c$ on the visual compactification $\overline Y$ (for example exponential polar coordinates with radius $r/(1+r)$). The marking identifies its boundary with the reference sphere at infinity.

The space $\mathcal C$ of oriented round circles is $S^2\times\mathbb R$. One description is by signed distance from a fixed origin to the corresponding hyperbolic plane and its oriented normal transported back along the perpendicular. Write $|C|$ for the absolute distance coordinate, and use a product metric $d_{\mathcal C}$. Write $[C]$ for the underlying ideal point set. Fix a countable dense list $C_i$. The map to compact subsets $C\mapsto[C]$ is continuous in Hausdorff distance.

## 2. The criterion

Choose increasing integers $L_k>k+1$ for $k=1,2,\ldots$. They are to work for arbitrarily large integers $m$ in the following test. All circle labels in the level-$m$ test have $i\le m$. Choose a unit vector $n_i\in S^2$ for each, and a polynomial map in the fixed chart
$$
 P_i:\{v\in n_i^\perp:\ |v|\le m\}\longrightarrow Y .
$$
These choices, and even their degrees, may vary freely from test to test. Orient $n_i^\perp$ by $n_i$ and write $G_i=(P_i,N_i)$ for the position and positive unit normal in the fixed frame. Use only regular maps. Set $b(i,v)=\max(|C_i|,|v|)$ and
$$
 D((i,v),(j,w))=d_{\mathcal C}(C_i,C_j)+|v-w|
$$
with vectors compared in $\mathbb R^3$. The following are the tests.

**Local geometry.** Everywhere on each disk,
$$
 P_i^*h\ \ge\tfrac12\, |dv|^2,\qquad
 |H(P_i)|\le1/m,\qquad |N_i(0)-n_i|\le1/m .
$$
Here the last condition is at the center only. For all $k\le m$, on $b(i,v)\le k$ bound the absolute coordinate values and all ordinary derivatives through order three by $L_k$, using operator norms on the domain planes.

**Two-point tests.** For $k\le m$ and both $b$'s at most $k$ require
$$
 \begin{array}{ll}
 D\le1/L_k &\Longrightarrow\ d_U(G_i(v),G_j(w))\le1/k,\\
 D\ge1/k &\Longrightarrow\ d_U(G_i(v),G_j(w))\ge1/L_k .
 \end{array} \tag{1}
$$
For embedded planes also impose the second line with $i=j$ and base distance alone, so distinct points on one disk cannot coalesce in projection. Retain the first two tests for the Gauss lifts.

**Escape.** For $k\le m$, whenever $b(i,v)\ge L_k$, require $d_h(P_i(v),o)\ge k$ for the fixed chart origin $o$.

**Ideal boundary.** For $L_k\le m$ and $|C_i|\le k$, require
$$
 \begin{split}
 d_c(P_i(v),[C_i])&\le1/k\quad (L_k\le |v|\le m),\\
 [C_i]&\subseteq \{z:d_c(z,P_i(\{|v|\le L_k\}))\le1/k\}.
 \end{split} \tag{2}
$$
All these conditions concern a finite collection of polynomials, the given metric and its first derivatives, distances on compact sets and the specified circles. There is no transverse differential equation and no unknown complete leaf or homeomorphism among the variables. **The condition on $h$ is that some common sequence $L_k$ passes these tests for unbounded $m$.** Strict margins in the necessity proof permit arbitrarily close polynomial approximation. Tests over entire compact disks are intended as compact inequalities, not as an assertion of machine decidability for an arbitrary smooth input.

If the two orientations of the same circle must give the same plane with opposite normals, take a dense list in consecutive opposite pairs, use even stages and require $n_{\bar i}=-n_i$ and $P_{\bar i}=P_i$ on the common vector plane. The induced orientations are then opposite.

## 3. A uniform ideal-boundary observation

We first prove a fact needed for necessity. Suppose $\Sigma_j$ are proper immersed minimal planes whose ideal boundaries lie in closed sets $E_j\subset\partial_\infty Y$ converging in Hausdorff distance to $E$. Every ideal accumulation point of points on $\Sigma_j$ belongs to $E$.

To prove it let $\zeta\notin E$. On the $h$-visual sphere at $o$ choose a smooth function $f$ between zero and one, equal to one near $\zeta$, supported away from $E$ and all sufficiently late $E_j$. Write $r=d_h(o,\cdot)$. For $\sec_h\le-a^2<0$, Rauch comparison on radial Jacobi fields bounds the angular oscillation of the radial extension of $f$ on any unit ball at large $r$ by $C e^{-ar}$. There exists a smooth extension $F$ on the end within this same order of the radial function and with
$$
 |\nabla F|+|\nabla^2 F|\le C' e^{-ar}.
$$
Indeed take a uniformly locally finite covering by small fixed balls with a subordinate smooth partition of unity of uniformly bounded first and second derivatives. Such a partition follows by normalizing fixed-radius bumps on a separated net, using bounded geometry of the cover of the compact manifold. Sum the partition functions times the values of the radial function at their centers. Subtract the value at the point when differentiating the partition sum. This proves the estimates and gives $0\le F\le1$.

Choose $0<\epsilon<a$ and take $R$ large. The function
$$
                 F-2e^{-\epsilon(r-R)}
$$
has positive Hessian trace on every two-plane on $r\ge R$. In fact Hessian comparison gives $\operatorname{tr}_P\nabla^2 r\ge a$ and $|\nabla_P r|\le1$, so the second term contributes at least $2\epsilon(a-\epsilon)e^{-\epsilon(r-R)}$. The function is negative at $R$ and has nonpositive upper limit on the ends of each of the indicated planes, by properness and the ideal-boundary assumption for that individual plane. A positive value would give a positive interior maximum on the plane, contrary to minimality and the trace inequality. Thus the same barrier bounds every plane in the tail, excluding convergence to $\zeta$. This proves the observation without assuming a uniform spanning radius.

## 4. Necessity

Suppose the desired conjugate foliation exists. The inverse images of its lifted planes under the conjugacy are whole reference leaves. In particular each Gauss lift is a proper embedded copy of $\mathbb R^2$ in $U$. The base immersion is proper too, as the unit sphere bundle has compact fibers over compact sets. We use the plane with its Gauss lift as parametrizing manifold.

The conjugacy may be taken to provide a continuous center on each lifted plane: take the images of the nearest points to the reference origin. If the initial leaf correspondence has not been indexed by its oriented circles, the indexing is continuous under the usual distinct oriented labeling. Indeed for a convergent sequence of reference leaves, every point of the limiting image leaf is approximated by points on the image leaves. Pass to a subsequence of their boundary circles converging as compact sets to a round circle or a singleton. The observation of §3 forces the ideal boundary of the limiting image leaf to lie in that set: approximate successively farther points on it by points on the corresponding sequence. This forces equality of the underlying circles. With the oriented marking one uses the continuous choice of side, or in the paired case lifts the underlying circle correspondence to the orientation double cover. For a conjugacy respecting the given circle labels no reindexing is needed.

The Gauss equation gives intrinsic curvature
$$
 K_\Sigma=\sec_h(T\Sigma)-\tfrac12|\mathrm{II}|^2<0 .
$$
The induced metric is complete by properness. By Cartan–Hadamard the intrinsic exponential map at the center identifies the whole tangent plane with the surface. Use the fixed frame to identify this tangent plane with $n(C)^\perp$ where $n(C)$ is the center normal. The resulting base map $P_C(v)$ has $P_C^*h\ge|dv|^2$ by Jacobi comparison. In the paired convention choose a common center for opposite orientations. For example replace the two centers of the same plane by their intrinsic midpoint.

We justify the compact-family smooth bounds needed in these parameters. A small closed plaque of a lifted leaf projects in base coordinates as a graph over a tangent disk. Nearby plaques, parametrized first by the topological conjugacy, are uniformly close in base and in normal directions. Their projection to that fixed tangent disk is locally a diffeomorphism in the smooth leaf structure, by the normal bound. On a smaller disk it has exactly one sheet: the boundary stays outside, and the degree on the smaller disk is the original degree one up to sign by uniform closeness. All local signs agree on the connected parameter plaque. This uses only that the leaf parametrizations are homeomorphisms. Hence the nearby graphs converge in $C^1$ on smaller disks, since their normals converge. Interior estimates for the uniformly elliptic minimal graph equation then give smooth convergence on still smaller disks. Equivalently, one first uses the interior gradient Hölder estimate for the bounded-slope equation and then Schauder bootstrapping. Cover a bounded intrinsic geodesic segment by finitely many such charts. Continuous dependence in the geodesic equation now gives continuity of the exponential parametrizations in $C^\infty$ on compact vector disks, locally in $C$. This argument also proves the continuity of the midpoint choice.

Consequently the center-normal vector bundle $V=\{(C,v):v\perp n(C)\}$ has a continuous map to $U$ by these Gauss parametrizations. It is bijective by the foliation and the intrinsic exponential charts, hence a homeomorphism by invariance of domain. This proves compact estimates for the two-point tests and the escape condition. For the ideal upper estimate, escape as $|v|\to\infty$ is uniform on compact circle sets. A failure of uniform approach to the specified circles would contradict §3 after extracting convergent circles. For the lower estimate every point of $[C]$ is approached on that individual surface. For any tolerance, continuity supplies neighborhoods of the pair (circle, ideal point) with a common finite-radius witness. Compactness of the incidence set over $|C|\le k$ supplies a common radius.

Choose $L_k$ large enough with slack in every inequality, for example using $1/(2k)$ in upper tolerances, $2/L_k$ in separation, and $k+1$ in escape. For each finite stage restrict to the indicated disks and approximate their coordinate maps in $C^3$ by polynomials on the closed disks. One can extend slightly beyond each disk, use a smooth compact cutoff, convolve by a narrow Gaussian, and truncate the resulting entire Taylor series on the disk. The metric and normal estimates are open under sufficiently close approximation on these finitely many compacts. Keep the exact $n_i$ as domain labels. This proves necessity.

## 5. Sufficiency and automatic coverage

Take successful stages tending to infinity. For each fixed $i$ pass to limits of $n_i$ and of the parametrizations on every bounded disk. Use orthogonal identifications of the varying domain planes tending to the identity after fixing a limiting plane. The third derivative bounds give $C^2$ compactness, and one diagonal extraction suffices. We get immersions with zero mean curvature, positive central normal $n_i$ and induced metric at least half the Euclidean metric. They are smooth by the minimal graph equation locally, in the sense of smooth immersed images. Smoothness of the original parameters beyond $C^2$ is unnecessary.

We give details of the extension to all circle labels, since control of tangencies just on a dense set without a modulus would not suffice. Applying (1) at zero makes $C_i\mapsto n_i$ uniformly continuous on compact label sets, using a slightly larger compact set for endpoints. It extends continuously. On the bundle $V$ with these normals, the dense-label maps $G_i$ are locally uniformly continuous by the first line of (1). In passing limits use $D<1/L_k$ and both sizes $<k$. These strict inequalities suffice since $k$ can be arbitrarily large. Thus the maps extend continuously to $G:V\to U$. For each new label the same compact $C^2$ bounds and extraction show that its extended lift comes from a minimal immersion on the full vector plane. The metric lower bound persists. Distinct bundle points have some $k$ with sizes $<k$ and $D>1/k$, so the second line of (1) gives injectivity of $G$. The optional projected test gives embeddedness on each individual plane. Escape passes using $b>L_k$ and shows that $G$ is proper because bounded parts of the vector bundle over compact circle sets have compact closure.

By invariance of domain the image is open, since both manifolds have dimension five. By properness it is closed. The target is connected, so $G$ is onto and a homeomorphism. In particular coverage has not been postulated in the tests. Each projected plane is proper by escape. For any fixed $C$ and $k>|C|$, (2) passes by continuity for $|v|>L_k$ and by compactness of the witness disk for the lower inclusion. As $k$ increases this gives exactly $[C]$ as the ideal boundary. The lower witnesses for an ideal point must escape every compact subset of $Y$ by the visual topology. Pairing passes directly if imposed.

## 6. Why the bundle homeomorphism gives the required conjugacy

The reference sphere bundle is the total space of the rank-two bundle $V_0$ whose fibers are the tangent planes of the hyperbolic leaves at their nearest points, using intrinsic exponentials. We must still compare $V$ and $V_0$ over $\mathcal C$, since a global choice of two basis vectors on the sphere of directions need not exist.

In our framing $V=n^*TS^2$. The map $n:\mathcal C\to S^2$ is a homotopy equivalence. Indeed it is the composite of the zero section of $V$, the homeomorphism $G$, and projection of $U=Y\times S^2$ to the normal coordinate. All three are homotopy equivalences. The same is true for the reference normal map $n_0$. Since $\mathcal C$ retracts onto $S^2$, the maps have degree $+1$ or $-1$ there. Thus $n$ is homotopic to $n_0$ or to a reflection composed with $n_0$. The differential of a reflection identifies its pullback tangent bundle with $TS^2$ as a real vector bundle. Homotopy invariance of pullbacks gives a bundle isomorphism $V_0\to V$. Composing the reference exponential identification, this isomorphism and $G$ gives the leaf-preserving homeomorphism asked for. Local bundle charts carry the fibers to a continuous foliation with smooth immersed base leaves.

## 7. If equivariance of the conjugacy is also required

The question is on the universal cover. Here is the supplementary test for a deck-equivariant conjugacy respecting the circle correspondence. Take the dense list closed under the countable deck group and choose a countable dense invariant list of marked points $z_j$ in the reference unit bundle with labels from that list. At each stage, for the first $m$ marked points whose labels occur, mark vectors $v_j$ of length at most $m$ in their respective disk domains, and set $y_j=G_{i(j)}(v_j)$. Add these compact tests, allowing a second sequence of increasing bounds $M_k$.

* On reference distance balls of radius $k$ about a fixed marker, bound $|v_j|\le M_k$, and impose the two implications (1) with $M_k$ instead of $L_k$ and reference and target point distances in place of $D,d_U$.
* For the first $m$ deck elements and all present relations $z_j=\gamma z_l$, require $d_U(y_j,\gamma y_l)\le1/m$.
* To avoid a restriction on growth of marked vectors as a function of the enumeration, one may take only the first $p$ markers and deck elements with $p\le m$ and $p\to\infty$ along the successful stages. Use the same convention for the balls $k\le p$ and include all those labels by enlarging $m$.

Necessity follows by taking the actual conjugacy images in the intrinsic charts, with slack before approximating on finitely many disks. Conversely extract the marked vectors diagonally as well. The two-point bounds extend the marked images to a continuous injective map on the entire reference bundle, equivariant by density. They lie over the required labels since $G^{-1}$ is continuous. Equivariance makes the map proper by cocompactness on the source and proper discontinuity on the target. Invariance of domain and connectedness give a homeomorphism. Since labels are preserved and the target fibers are disjoint, the map is onto each corresponding leaf. This variant avoids assuming that an arbitrary bundle isomorphism in §6 descends to the quotient.
