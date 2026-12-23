# PC-14296 | Symmetry breaking for high-activity hyperbolic disks

Let $`G=\operatorname{Isom}(\mathbb H^2)`$. There is an **open set of radii containing a ray $`(R,\infty)`$ and a neighborhood of every $`r_n`$**, where

$$
 \cosh(2r_n)=\cot(2\pi/n)\cot(\pi/n),\qquad n\ge7,
$$

with the following properties. For each such fixed $r$ and all sufficiently large $\lambda$ there exists a Gibbs state extreme in the full Gibbs simplex which is **not** $`G`$-invariant. Moreover, every invariant Gibbs state sufficiently near optimal coverage (with a gap depending only on $`r`$) has nontrivial tail and gives positive decomposition mass to non-invariant extreme states. Such high-density states can be obtained in class (i) of the question, with the same sequence of quotients working for all sufficiently large activities.

We use the periodic optimizer and approximation results in [Bowen, Michelen and Perkins (BMP)](https://arxiv.org/pdf/2607.23873), Theorems 3, 4, 22 and 24. We address their Question 67. Coexistence of two invariant laws alone would not establish symmetry breaking. Our main step is an entropy obstruction for invariant **tail-trivial** Gibbs laws, proved using auxiliary stationary local updates. These updates are only a proof device. We do not determine the tail of the empty-start limits in class (ii), assert a conclusion for every quotient sequence or cover all positive radii.

## 1. Edge entropy forced by tail triviality

Choose a torsion-free cocompact surface lattice and a free rank-two subgroup $F=\langle s,t\rangle$ (for example take the fundamental group of an embedded incompressible one-holed torus). Use the lattice tessellation by bounded fundamental cells with equivariant boundary allocation. It is locally finite and $F$ acts freely on the cells.

For any finite-valued measurable observable $X$ write $`X_g(\omega)=X(g^{-1}\omega)`$. We prove that every invariant tail-trivial hard-disk Gibbs law satisfies

$$
 H(X_e,X_s)+H(X_e,X_t)\ \ge\ 3H(X_e). \tag{1}
$$

This is the edge-vertex inequality familiar from [Backhausz, Gerencsér and Harangi](https://arxiv.org/abs/1706.04937). We adapt the information allocation method of [Csóka, Harangi and Virág](https://arxiv.org/abs/1811.09560) by conditioning on a random initial configuration.

Connect distinct cells at set distance at most $2r$ (one may add a fixed positive margin). This graph has uniformly bounded degree. At each step take fresh independent continuous priorities and update cells whose priority is strictly smaller than every neighbor's. Resample their interiors independently from the conditional hard-disk law using independent fresh uniform seeds. Given the chosen independent set, this update is conditional expectation onto its complement in $`L^2(\mu)`$. Indeed finite subsets have product conditional laws by DLR, depending only on the complement of the entire set. This proves the assertion for the countable set by cylinder tests. Each finite-cell observable after finitely many steps uses only finitely many seeds and initial cells.

The transition $P$ is an average of orthogonal projections, hence a positive self-adjoint contraction. Its fixed functions belong to the range of almost every such projection by the mean squared residual identity. Each cell is selected with positive probability. Thus a fixed function is measurable off each individual cell. It is then measurable off every finite union of cells. To see this, for almost every exterior, the conditional law inside a finite union is the finite Poisson law restricted to allowed configurations. Erasing one cell sends it to an absolutely continuous law with respect to that same conditional law, by the positive probability of an empty cell and heredity of the constraint. The function agrees almost surely with its value after each erasure and consequently after erasing the entire union. Exhaustion and the reverse martingale theorem now put it in the tail. Under tail triviality $P^j f$ tends to the constant mean in $L^2$ by the spectral theorem.

Start the chain with $`\omega_0\sim\mu`$. For a finite-valued finite-cell $X$, set $`Y_g=X_g(\omega_j)`$. For each singleton vertex or edge $A$ of the right Cayley tree of $F$, allocate $`H(Y_A\mid\omega_0)`$ among the finitely many fresh seeds it uses. Order all space-time seeds by extra independent continuous marks. For fixed order assign to seed $i$ the conditional mutual information of $`Y_A`$ with that seed given $`\omega_0`$ and earlier seeds, then average over the ordering. Call the result $`a_i(A)`$. Unused seeds are independent, so using a common order and adding irrelevant earlier seeds makes no difference. The chain rule gives the asserted allocation, and for each edge $uv$,

$$
 a_i(uv)\ge\max(a_i(u),a_i(v)).
$$

For a fixed seed the vertex weights have finite support, by finite dependence and properness of the cell action. Each finite vertex set of the four-regular tree meets at least three times its size in unoriented edges, counting internal edges just once (subtract at most its size in internal edges from the degree sum). Integrate this bound over superlevel sets. Hence $`\sum_{uv} a_i(uv)\ge3\sum_v a_i(v)`$. Sum over one representative seed per $`F`$-orbit. By invariance, summing on all edges for one representative equals summing over its seed orbit at the two edges $es,et$. The corresponding vertex identity uses $e$. All sums are nonnegative. This proves (1) for the conditional entropies given $`\omega_0`$.

Conditional output probabilities are $P^j$ applied to cylinder indicators. Their $L^2$ convergence to constants gives convergence of the conditional entropies to the ordinary stationary entropies. Approximation by finite-cell observations proves (1) for every finite observable. The argument also applies to any equivariant factor, in particular the closed union of the disks.

## 2. A gap from periodic optima

Property (1) for all finite observations is closed under weak convergence on a metrizable compact $`G`$-space. Test first with finite continuity partitions of the limiting law, then approximate any measurable partition in measure by these. We use the compact space of closed subsets of the plane with the local closed-set topology, as in BMP.

No periodic orbit law with discrete lattice stabilizer $\Gamma$ satisfies (1). Pull observations back to the smooth three-dimensional finite-volume space $G/\Gamma$ with normalized Haar volume. Fix a compact portion of mass $1-\delta$ or more, $`\delta<1/3`$, covered by finitely many relatively compact coordinate boxes. Partition that portion into mesh-$`h`$ cubes in these charts with overlaps assigned in order, leaving one exterior atom. Each inside atom has mass at most $C h^3$, so

$$
 H(X)\ge (1-\delta)3\log(1/h)-O(1).
$$

A fixed generator or its inverse maps any inside atom into at most a bounded number of inside cubes and possibly the exterior atom. This follows by bounded derivatives on compact chart closures, using charts extending past those closures. There are $`O(h^{-3})`$ atoms in total. Thus each of $`H(X_s\mid X_e),H(X_t\mid X_e)`$ is at most $`3\delta\log(1/h)+O(1)`$. Their sum is less than $`H(X_e)`$ for small $h$, contradicting (1). The orbit identification is Borel by the continuous injective map from the homogeneous space. This argument also works for a noncompact finite-volume orbit.

Consequently near each unique periodic optimizer radius $`r_n`$, and also near the horoball endpoint $\infty$, there is a uniform positive gap between $`D_{\rm opt}`$ and the coverage of invariant laws satisfying (1). Otherwise take radii tending to that endpoint or radius and almost optimal such laws. Pass to a weak limit of the closed unions. Coverage is upper semicontinuous since containing the origin is a closed event. By continuity of $`D_{\rm opt}`$ (BMP Theorem 24) and uniqueness (Theorems 4 and 22), the limit must be the periodic law, impossible by closedness of (1).

Here are details of the support assertion in this limit. At a finite positive limiting radius it follows by local compactness and separation of centers. At diverging radius, balls meeting any fixed compact set have uniformly bounded count. For each one, fit a unit subball in a fixed enlargement of the compact set. By diagonal extraction their local limits are disjoint-interior horoballs, except for a possible whole-plane limit from a ball containing the origin to diverging depth. Empty unions are allowed. The whole-plane exception has zero probability. In an invariant packing of radius $u$ the probability of depth at least $M$ in a single disk is at most $`\operatorname{area}(B_{u-M})/\operatorname{area}(B_u)`$ by intensity, tending to $e^{-M}$ as $u\to\infty$. Couple the closed unions to converge almost surely. On a whole-plane limit the depths must tend to infinity, since locally finitely many disjoint-interior horoballs cannot cover the plane (a boundary arc has points away from tangencies). Apply the bound at every $M$. This justifies the support assertion even at infinity.

## 3. Producing states of class (i)

Fix a radius in the gap set and a positive gap $\eta$ as above, so invariant Gibbs states of coverage above $`D_{\rm opt}(r)-\eta`$ cannot have trivial tail. BMP Theorem 25 already supplies some such invariant states for all sufficiently high activities. To ensure also the precise optimal-density requirement on quotients, we give the following choice of surfaces.

For any $`\epsilon>0`$ there is a closed orientable hyperbolic surface carrying embedded disks of a radius $`r'>r`$ whose count per area times $`\operatorname{area}(B_r)`$ exceeds $`D_{\rm opt}(r)-\epsilon`$. Use continuity and periodic approximation at a slightly larger radius ([Bowen](https://arxiv.org/pdf/math/0304344), BMP Theorems 3 and 24), and pass to a torsion-free orientation-preserving cover. If necessary one can close cusps as follows. The finitely many disks are compact. Take a pants decomposition and replace cusp lengths by small positive geodesic lengths, keeping the other lengths and twists fixed. On compact cores the metrics converge smoothly by the right-angled hexagon construction of the pants (the shrinking cuffs recede down the limiting cusps). Take the core with a buffer wider than twice the disk radius, so no shorter paths through its exterior enter the distance tests. A small loss of disk radius still leaves strict slack. Double across the geodesic boundary. Area before doubling is unchanged by Gauss–Bonnet and both count and area double. This proves the claim.

Choose one such fixed surface with error below $\eta/4$. Choose also surfaces with errors tending to zero. By the [Ehrenpreis theorem of Kahn and Markovic](https://arxiv.org/abs/1101.1330), finite covers of the fixed surface and of each successive surface are quasiconformally equivalent with dilatation as close to one as desired. Transfer the successive packings to the corresponding covers of the fixed surface, decreasing radius to $r$. Indeed normalized lifts of maps with dilatation tending to one converge subsequentially on compact sets to hyperbolic isometries by quasiconformal compactness, also for their inverses. Normalizing any first point to the origin shows uniformly that distances at least $2r'$ cannot drop below $2r$ for sufficiently small distortion. Apply this to all lifts, including distinct lifts of the same center. Choose distortion separately for each positive slack. Areas of matched covers agree by Gauss–Bonnet. Thus their maximal radius-$`r`$ densities approach the optimum, while the **fixed** larger-radius packing also lifts to every one.

Pass to further covers with injectivity radius tending to infinity. A compact surface has finitely many conjugacy classes below any fixed length and its group is residually finite, so finite-index normal subgroups can avoid these classes. Both packing bounds persist. Apply BMP Lemma 27 to the fixed slack to obtain mean density above $`D_{\rm opt}(r)-\eta/2`$ uniformly for all sufficiently high activities. At fixed activity every subsequential invariant lift limit is Gibbs by local DLR and retains this lower bound. For detail, the interaction neighborhoods of fixed bounded balls embed eventually. The conditional kernel on a ball applied to a continuous local function is continuous at configurations avoiding its boundary and that of the interaction neighborhood, by dominated convergence in the finite Poisson integral (distance equality has area zero and the empty term gives a positive denominator). The exceptional boundaries have zero expected count by invariance. Pass the DLR identities for an exhaustion of balls, then use consistency. Coverage likewise passes since a fixed point lies on a disk boundary with probability zero and the centers are uniformly separated. These are states of class (i).

## 4. Why symmetry actually breaks

Disintegrate a high-density invariant state over its tail. The conditional laws are almost surely tail-trivial Gibbs laws. One direct justification uses a countable determining family of bounded local functions and an exhaustion by balls. The DLR identities persist upon conditioning on tail events. For each test the exterior conditional means, given by the corresponding ball kernels, converge by reverse martingale convergence to its tail conditional mean. Within almost every conditional law these same functions therefore converge to a constant, its integral of the test. Applying reverse martingale convergence there and using the determining family proves tail triviality. Tail-trivial Gibbs laws are extreme, since the density of any dominated Gibbs component is measurable off every ball by equality of the conditional kernels.

If almost all these components were invariant, each would obey (1) and have coverage at most $`D_{\rm opt}(r)-\eta`$. Averaging contradicts the strict density bound. Thus a positive fraction are non-invariant extreme Gibbs states. This last step avoids identifying non-extremality alone with symmetry breaking.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
