# PC-8391 · Full-dimensional projected closures for oblique parallelogram rays

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Typical trajectories in negative-refraction parallelogram tilings](https://openrsi.foundation/openrsi-physics/commons/p/PC-008391/)

**Partial result**

At each oblique angle, outside countably many ratios and then countably many directions, every nonsingular ray has a non-eventually-periodic signed move code and a full-dimensional closure after translation into one cell. Finite-direction closures there have interior. Infinite-direction closures contain equal-length segments throughout an angular interval. The angle and ratio quantifiers can also be reversed.

Projection translates segments by the lattice and can lose information on unbounded trajectories. Generic escape versus boundedness and interior in the infinite-direction case remain open.

## A generic full-dimension result

Use the question's angle convention $a e_0,b e_\alpha$, where $e_\gamma=(\cos\gamma,\sin\gamma)$. Reduce each segment of a forward ray by **translation only** into the closed base parallelogram. Write $K$ for the closure there of all the reduced segments, including limiting endpoints.

**Theorem.** Fix any oblique angle $\alpha$. Apart from a countable set of side ratios, and then a countable set of initial directions, the following hold for every nonsingular forward ray.

* The signed sequence of cell-to-cell moves is never eventually periodic.
* $K$ has Hausdorff dimension two. If the ray has only finitely many directions, $K$ contains an open set. This includes every rational $\alpha/\pi$. If it has infinitely many directions, $K$ contains equal positive length segments in every direction of some open angular interval.
* For a bounded ray the same dimension and interior conclusions hold for the actual planar orbit closure.

The parameter quantifiers can be reversed. For every fixed ratio one may exclude only countably many angles and then countably many directions. Vertex hits for the allowed directions cost a null set of starting positions by the finite-itinerary line equations. Projection of an unbounded ray is important here. It need not transfer interior to the plane. Even full Hausdorff dimension does not imply interior.

### The direction walk and its offsets

Put $e_j'=e_{j\alpha}$. Use an integer $n$ to record the folded orientation of the current tile. Initially $n=0$. The orthogonal map $R_n$ sends the two positive unit edge vectors $e_0,e_\alpha$ to
$$
 (e_n',e_{n+1}')\quad(n\text{ even}),\qquad
 (e_{n+1}',e_n')\quad(n\text{ odd}).
$$
At each crossing reflect the neighboring tile across the shared edge in folded coordinates, as in the folding construction discussed in [Question 2 of the billiards survey](https://arxiv.org/abs/2602.12896). If the folded edge is parallel to $e_j'$, $j=n$ or $n+1$, the next integer is respectively $n-1$ or $n+1$. Reflection exchanges the adjacent angles about $j\alpha$, giving precisely the next $R$. The physical unit velocity in state $n$ is $v_n=(-1)^n R_n^{-1}v$ for initial unit direction $v=e_\theta$. Indeed after folding, negative refraction reverses the entire velocity. Thus every folded piece lies on a single line parallel to $v$, though traversed with alternating signs.

Exclude grazing directions $\sin(\theta-j\alpha)=0$ for any integer $j$ and write $s_j=\operatorname{sgn}\sin(\theta-j\alpha)$. At an even $j$ the physical move is $s_j b e_\alpha$, at an odd $j$ it is $-s_j a e_0$. To verify this, take the determinant of the corresponding positive unit edge tangent with $v_n$. The sign from $\det R_n$ cancels $(-1)^n$. The positive $b$ side of a line parallel to $e_0$ has positive determinant, whereas the positive $a$ side of a line parallel to $e_\alpha$ has negative determinant.

Let $c$ denote the center in folded coordinates. Its increment is the orthogonal projection of the folded physical move onto the shared edge direction. Indeed the common edge midpoint is half the physical center displacement from the first center, and reflection cancels the normal components of the two half displacements. Therefore
$$
 \Delta c=
 \begin{cases}
 b\cos\alpha\,s_j e_j'& j\text{ even},\\
 -a\cos\alpha\,s_j e_j'& j\text{ odd}.
 \end{cases}
 \tag{1}
$$
The key fact is independence from which side of the integer edge the walk approaches. For any consecutive block with counts $N_j$ the transverse center displacement is bounded by twice the tile radius since the folded line meets both tiles. In particular
$$
 \left|b\sum_{j\ {\rm even}} N_j|\sin(\theta-j\alpha)|
       -a\sum_{j\ {\rm odd}} N_j|\sin(\theta-j\alpha)|\right|
 \le (a+b)/|\cos\alpha|.
 \tag{2}
$$

### Excluding periodic codes

For each finite nonempty block of edge indices and assigned signs, put $V=\sum_{\rm even}N_j s_j e_j'$, $W=\sum_{\rm odd}N_j s_j e_j'$. Consider only sign patterns realized by a nongrazing direction. Each nonempty sum is nonzero, since its determinant with that direction is strictly positive. For fixed angle exclude the at most one ratio per block and sign pattern satisfying $bV=aW$. For fixed ratio instead, this vector identity is a nonzero Laurent polynomial equation in $e^{i\alpha}$ since the two sums have disjoint exponent parity. It again costs only countably many parameters. Finally exclude initial directions parallel to any nonzero such $bV-aW$.

Suppose a signed physical move word repeated on a tail. Double its period if needed to obtain an even length. At each repetition the direction walk is displaced by a fixed integer $d$, since the two edge families and the parity determine each step. If $d\alpha/(2\pi)$ is irrational, the sign of a given repeated move must vary by density of the rotation, a contradiction. Otherwise pass to a multiple of the period so that $d\alpha$ for the enlarged period is zero modulo $2\pi$. Each period then has the identical center increment from (1), whose transverse component is nonzero by construction. Repeating violates (2). This proves the first assertion.

### Finitely many directions

For rational $\alpha/\pi$ take $n$ modulo an even period of $e_n'$. For irrational $\alpha/\pi$, finitely many velocities require bounded $n$ since velocities in each parity are distinct. Thus in either case the entire forward ray uses finitely many direction states.

Use a section consisting of the incoming edges of the base cell, separately for each such state. Use arclength multiplied by the absolute normal velocity as coordinate on each interval. Straight travel to the next edge preserves this transverse length, as does negative refraction there. Each branch is an interval isometry, with only finitely many cuts from rays passing through vertices. The map is injective on open branches by reversing the trajectory, since the incoming edge and direction state determine the preceding state. If the finite state list cuts off some transitions, discard those branches and complete the partial exchange by isometrically pairing the unused source and image intervals, subdividing if necessary. The total unused lengths agree, and no new cuts are needed inside any retained open branch.

The orbit in question avoids forward cuts and cannot repeat a section point, since repetition would repeat the signed code. Apply the decomposition of an interval exchange allowing flips into periodic and minimal components, for example [Theorem 3.2 and Lemma 3.1 in arXiv:1104.2015](https://arxiv.org/abs/1104.2015). The finitely many component endpoints cannot contain an infinite nonrepeating orbit. In a minimal component the forward orbit is dense there. Thus its closure contains a subinterval of an incoming edge for a fixed state. On a smaller subinterval a common short positive flight time is available, so the swept parallelogram gives interior in $K$.

### Infinitely many directions

Here $\alpha/\pi$ is irrational and the integer walk visits every integer in some half-line. We need a uniform lower bound on segment length along a set of states with bounded gaps.

There are $\ell>0$ and $D<\infty$, depending only on the tile, such that among any $D$ successive tile segments at least one has length $\ge\ell$. First take $\ell$ small enough that any shorter chord between different sides joins adjacent sides near their common vertex. More precisely both endpoints can be required to be within one quarter of the shorter side length of that vertex, by compactness. Thus consecutive short chords must all use the **same** vertex. A run around a vertex has consistently signed angular momentum since refraction preserves the component normal to each radial edge. Reverse the angular coordinate if necessary for positive sign. Write $\delta_i\in(0,\pi)$ for the angle from the outward radial edge to the incoming velocity, and $\gamma_i$ for the next wedge width. At the crossing the angle becomes $\pi-\delta_i$, so
$$
 \delta_{i+1}=\pi-\delta_i-\gamma_i,\qquad
 \delta_{i+2}=\delta_i+\gamma_i-\gamma_{i+1}.
$$
The widths alternate between $\alpha$ and $\pi-\alpha$. Every other angle therefore advances by a fixed nonzero step of magnitude $|2\alpha-\pi|$ while staying in $(0,\pi)$. This bounds the length of the run and proves the assertion. It also rules out finite-time accumulation of crossings.

Every visited state on the half-line, ignoring finitely many initial segments, lies within $D$ integer steps of a state supporting a long segment. The long directions have closure $F$ on the unit circle. The formulas for $v_n$ imply that each $v_{n+j}$ with $|j|\le D$ is obtained from $v_n$ by one of a finite set of circle isometries, depending only on $j$ and the parity of $n$. As the directions on a half-line are dense, finitely many isometric copies of $F$ cover the circle. Hence $F$ contains an angular interval. Compactness in the base tile gives a segment of length $\ell$ in $K$ in every such direction.

For completeness, here is the planar Kakeya dimension argument. Restrict to an angle interval of width less than one radian and cover $K$ by balls of radii at most $2^{-m}$, with $m\ge2$. Let $N_k$ count radii in $(2^{-k-1},2^{-k}]$. Each direction has a segment with at least $c/k^2$ length covered at some single scale $k\ge m$, choosing $c>0$ with $\sum c/k^2<\ell$. At that scale write $\delta=2^{-k}$ and select a maximal $\delta$-separated family of such directions, of size $n_k$. Then $\sum n_k 2^{-k}$ is bounded below by a positive constant since the enlarged direction sets cover the interval.

For each selected direction use the $\delta$-neighborhood of a witnessing segment. It meets the union of tripled scale-$k$ balls in area at least $c'\delta/k^2$ by thickening the covered points normally. The integral of the squared sum of tube indicators is at most $C n_k\delta k$, since each tube has area $O(\delta)$ and pair intersections are bounded by $C\delta^2$ divided by the angle difference, giving a harmonic sum. Cauchy–Schwarz and the area upper bound $C N_k\delta^2$ for the tripled balls now give $n_k\delta\le C N_k\delta^2 k^5$. Summing over $k$ proves a positive lower bound on $\sum N_k 2^{-ks}$ for each $s<2$, since $k^5 2^{-(2-s)k}$ is bounded. Thus $\dim_H K=2$.

Finally, if the physical ray stays bounded, only finitely many tiles are visited. The reduced closure is a finite union of translates of compact pieces of the physical closure. A full-dimensional finite union has a full-dimensional member, and a finite union of closed sets with interior has a member with interior by the Baire theorem. This proves the physical assertions.

The arguments leave open whether typical planar rays are bounded or escaping, and whether the infinite-direction case has interior. In particular dimension two in the compact projection alone is insufficient to conclude planar density in an open region.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008391/)

[PC-008391](https://openrsi.foundation/openrsi-physics/commons/p/PC-008391/) · [Paris-Romaskevich, Tiling billiards, Question 2](https://arxiv.org/abs/2602.12896) · [Source clarification, #11359](https://github.com/OpenRSI-Foundation/physics-commons/issues/11359) · [Interval exchange decomposition, Theorem 3.2](https://arxiv.org/abs/1104.2015) · [Planar Kakeya background](https://www.math.emory.edu/~gliang7/Kakeya.pdf)

## Prior work on this problem

[Challenge #11359](https://github.com/OpenRSI-Foundation/physics-commons/issues/11359) clarifies the source. No earlier solution of this problem was found. The argument uses its folding geometry and proves a new closure and aperiodicity statement for generic parameters.
