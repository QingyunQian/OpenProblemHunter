# PC-2957 · A uniform subexponential bound for a prescribed macroscopic circuit in the planar loop O(n) model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Existence of macroscopic loops in finite planar domains for the loop O(n) model at x = 1 and 1 < n <= 2](https://openrsi.foundation/openrsi-physics/commons/p/PC-002957/)

**Partial result**

The probability of a cycle inside the domain enclosing the central ball of radius floor(r/4) is at least exp(−o(r)), uniformly over exteriors. In addition, some contained cycle encloses a ball of radius L(r) with probability tending to one uniformly, for a deterministic L(r) such that L(r)/log r tends to infinity.

The entropy cost is sublinear because all edits occur on two deterministic rings. No decay rate for spin connectivity or uniform RSW estimate at x=1 is assumed. L(r) is nonexplicit and may be sublinear.

## Two-ring surgery

Fix $1<n\le2$ and $x=1$. Use face distance on the dual triangular lattice. Write $E_r$ for the existence of an occupied cycle inside $B_{2r}$ strictly enclosing the entire concentric ball $B_{\lfloor r/4\rfloor}$. I prove
$$
 \lim_{r\to\infty} \frac1r\log \inf_\xi {\bf P}^{\xi}_{B_{2r},n,1}(E_r)=0. \tag{1}
$$
In fact one may demand that the cycle stay in the annulus between radii $\lfloor r/3\rfloor-1$ and $\lceil 5r/3\rceil+1$. Radii for the proof are integers. The same estimates with bounded rounding changes apply to real radii.

### Large spin clusters occupy a vanishing fraction of the area

Represent the full even edge configuration by signs on faces, with occupied edges precisely between unlike signs. This is possible by propagating one initial sign, since the parity around each elementary dual triangle is even and such triangles generate finite cycles. It is unique up to a simultaneous flip. Fix a reference sign far outside the domain. A monochromatic face path traverses only unoccupied edges.

Call a face long if connected by such a path to face distance $d=\lfloor r/20\rfloor$ from itself. Then, uniformly over the exterior,
$$
 \mathbb E\#\{\text{long faces within distance } 7r/4\}=o(r^2). \tag{2}
$$
Here are details of the limit argument, as the specification need not be continuous. Conditional on all edges outside a smaller domain the same finite-volume rule holds inside. Indeed components meeting the larger domain and missing the smaller one contribute a fixed count, and every component meeting the smaller domain is counted also in the larger one. This applies to bi-infinite paths as well as cycles. We may thus work in the induced ball of Crawford, Glazman, Harel and Peled of radius $\lfloor 7r/4\rfloor$, which is contained in the original domain for large $r$. This choice also avoids any issue of induced versus face boundary edges.

If (2) fails, choose a sequence of deterministic exterior configurations for these induced balls violating the corresponding density conclusion, by conditioning. Recenter at a uniform face of the ball. A subsequential local limit exists by compactness and is a translation-invariant Gibbs measure by Proposition 4.11 of Crawford, Glazman, Harel and Peled. An $O(r)$ discrepancy in boundary faces does not affect the normalized average. By the first part of Theorem 2 of Glazman, Harel and Zelesko the root is surrounded by infinitely many occupied cycles almost surely. In particular it cannot have an infinite monochromatic path to infinity. For any fixed $D$, the probability of being long is eventually bounded by the probability of reaching distance $D$ across unoccupied edges, a cylinder event. Pass to the limit and then let $D$ increase. This rules out any positive limiting density and proves (2).

### Restricting the edits to two rings

Write $S_j$ for the faces of distance $j$. In each of the two ranges
$$
 [r/2,2r/3],\qquad [4r/3,3r/2]
$$
choose an integer $j_1,j_2$ respectively minimizing the expected number of long faces on its ring. By (2) there are deterministic numbers $\varepsilon_r\downarrow0$ independent of the exterior such that the sum of these expectations is at most $\varepsilon_r r$. The indices may depend on the exterior and the law, but are fixed before the sample is drawn. With probability at least $1/2$ their union has at most $b_r=\lceil2\varepsilon_r r\rceil=o(r)$ long faces.

On this set of inputs make the following simultaneous changes using the original long-face labels.

* Change each long minus on $S_{j_1}$ to plus.
* Change each long plus on $S_{j_2}$ to minus.

All affected edges are internal. In the result there is no monochromatic path from $\lfloor r/3\rfloor$ to $\lceil5r/3\rceil$. Indeed a minus path would first have to run to radius $\lfloor r\rfloor$ without touching the outer edit ring. Its initial segment to that radius is an original minus path, since only minuses were removed there. A visit to the inner ring on this segment would be long by the radial distance to the starting face, so was removed. A plus path is excluded in exactly the reverse traversal from the outer radius down to $r$, using solely the outer edit ring. This argument allows repeated visits and arbitrary detours by taking the first hit of $r$ in the appropriate orientation.

Take all faces within radius $\lfloor r/3\rfloor$ and close this set under reachability through unoccupied edges in the edited configuration. The result is finite and misses radius $\lceil5r/3\rceil$. Every boundary edge is occupied. Its boundary graph is even by the three faces at a honeycomb vertex, hence a disjoint union of simple cycles. At least one separates the center from infinity by parity of crossings on a generic ray. The connected inner disk is disjoint from the boundary away from its rim, so this cycle strictly encloses $B_{\lfloor r/4\rfloor}$ for large $r$. It also stays in the asserted annulus.

### Weight and multiplicity

Changing one face toggles its six boundary edges. A component lost or gained must touch a vertex of that hexagon and there are at most six such components on each side of the edit. Thus the change of the counted number in absolute value is at most six, even for exterior paths. The weight of an edited configuration is at least $n^{-6b_r}$ times the input weight.

Given an output and the subset of changed faces, toggling their hexagons recovers the original edges uniquely. Both rings together have at most $20r$ faces, since $|S_j|=6j$ for $j>0$. Therefore
$$
 {\bf P}^{\xi}(E_r)\ \ge\
 \frac{n^{-6b_r}}{2\sum_{i=0}^{b_r}\binom{20r}{i}} .
$$
For large $r$ the logarithm of the sum is bounded by $\log(b_r+1)+b_r\log(20er/b_r)=o(r)$. This proves (1). Allowing edit sites throughout the area instead would introduce a potentially uncontrolled factor involving $\log r$.

### Amplification for a movable center

Let $p(s)$ be the infimum in (1) at radius $s$. For every fixed integer $j\ge1$ and all sufficiently large $r$, $s=\lceil j\log r\rceil$ satisfies $p(s)\ge r^{-1/2}$ by (1). Choose deterministic increasing cutoffs so this holds for all $r$ after the $j$th cutoff and also $s\le r^{1/3}$. Use the largest such cutoff passed by $r$, with cutoffs tending strictly to infinity. Then $s/\log r\to\infty$.

Pack at least $c(r/s)^2$ vertex-disjoint translated copies of $B_{2s}$ inside $B_{2r}$, for example by a maximal set of centers in $B_r$ separated by $5s+5$, using quadratic face growth. Conditional on the entire exterior of any copy the success probability is at least $p(s)$. The other copies' events are exterior-measurable. Successive conditioning bounds the probability of no success by
$$
 \exp[-c(r/s)^2r^{-1/2}]\longrightarrow0 .
$$
Thus with probability tending uniformly to one some contained cycle encloses a ball of radius $L(r)=\lfloor s/4\rfloor$ and $L(r)/\log r\to\infty$. Neither this amplification nor (1) yields a positive constant probability at a fixed linear fraction of $r$.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002957/)

[PC-002957, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/147.json) · [Crawford, Glazman, Harel and Peled, Proposition 4.11](https://arxiv.org/pdf/2001.11977) · [Glazman, Harel and Zelesko, Theorem 2](https://arxiv.org/pdf/2508.20917) · [Discussion of the Gibbs kernel discontinuity, Remark 2.4](https://arxiv.org/pdf/2306.01527)

## Prior work on this problem

Crawford, Glazman, Harel and Peled prove a torus result and a recentered Gibbs limit theorem. Glazman, Harel and Zelesko prove infinite nesting for translation-invariant Gibbs measures. I use these as inputs to a finite-volume surgery with arbitrary exterior wiring, obtaining a centered annulus bound and an amplified inradius conclusion. I found no matching Physics Commons submission. [Issue #2957](https://github.com/OpenRSI-Foundation/physics-commons/issues/2957) concerns PC-8328.
