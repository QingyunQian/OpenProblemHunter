# PC-91516 · A weighted escape inequality for the cubic mirror model and an O(M log³ M) bound on exceptional scales

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a ray escape forever in the fully occupied cubic Lorentz mirror model?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091516/)

**Partial result**

Set $F(r)=r^2\Pr(A_r)$ and $U(r)=\max(2,F(r))$. I prove $\sum_{2^j\le R,\ j\ge1} [U(2^j)\log^2 U(2^j)]^{-1}\le C\log U(R)$. The number of dyadic scales with $F\le M$ is therefore $O(M\log^3 M)$ for $M\ge2$, improving the $O(M^4\log^2(2M))$ estimate of Kuang [#16092](https://github.com/OpenRSI-Foundation/physics-commons/issues/16092).

The spatial argument counts visited cells at all finer resolutions and uses the Jones–Okikiolu theorem on finite networks lifted from the torus. It allows decay of the escape probability to zero.

## Main estimate

Let $A_r$ denote the event that the forward trail starting with the oriented edge reaches sup distance $r$ from its tail before completing a circuit. Write $a(r)=\Pr(A_r)$ for escape in the specified positive orientation from a fixed edge, $F(r)=r^2a(r)$ and $U(r)=\max(2,F(r))$. I obtain, for every integer $R\ge2$,
$$
\sum_{1\le j,\ 2^j\le R}
\frac{1}{U(2^j)\log^2 U(2^j)}
\le C\log U(R). \tag{1}
$$
All unspecified constants are absolute. For $M\ge2$, apply (1) with $R$ any dyadic radius satisfying $F(R)\le M$. Each such radius up to $R$ contributes at least $1/(M\log^2 M)$. Thus
$$
\#\{j\ge1:F(2^j)\le M\}\le C M\log^3 M. \tag{2}
$$
For instance, among the first $m$ dyadic scales at least half have $F$ at least $cm/\log^3(2m)$, by reducing $c$. This concerns finite-range escape and leaves the positivity of $\theta$ open.

Kuang [#16092](https://github.com/OpenRSI-Foundation/physics-commons/issues/16092) proved $O(M^4\log^2(2M))$ for this count using a temporal chord energy. I use a spatial flatness test, and bound the sum over coarse scales separately at **every finer resolution**. The resulting inequalities multiply. They also allow different values of $M$ at different scales in (1).

## 1. Winding and a local test

Take $N=2R-1$. A seam perpendicular to the first axis in the side-$N$ torus has odd size. Circuit decomposition therefore gives a winding circuit with nonzero first-coordinate winding. For every edge of any nonzero-winding circuit, starting in its positive coordinate orientation, the lift after one lap has moved by at least $N$ in sup norm. Before reaching distance $R$ the sites read lie in a translate of the open radius-$R$ cube, with distinct residues for distinct sites. Thus the expected total length of all nonzero-winding circuits is at most $3N^3a(R)\le12U(R)N$. With probability at least $3/4$ one such circuit has length at most $48 U(R)N$. This is the seam argument of Brisbourne and Grenfell and the length estimate used by Kuang.

At a dyadic radius $r=2^j\le R$ choose
$$
q=\lceil\log_2 U(r)\rceil,\quad M=2^q,\quad
D=2^{\lceil\log_2 q\rceil},\quad
L=KDr,\quad s=\lfloor br/\sqrt M\rfloor,\quad w=1/(MD^2)
$$
for small fixed $b>0$ then large fixed power of two $K$. We have $q\ge1$ and $w\asymp 1/(U(r)\log^2 U(r))$. Keep only scales with $s\ge20$, $L\le N/B$ for a large absolute $B$. Discarding smaller $s$ costs a bounded sum since $w\le C/r^2$ there. Larger $L$ cost a bounded sum by $w\le C(r/N)^2$. At each common $L$ keep one scale with maximal weight. The $D$ values for tied scales are distinct powers of two and $M$ increases with $D$. Their weights thus sum to at most $4/3$ times the maximum.

For a lattice center, ask whether any outward boundary edge of its radius-$4s$ cube continues to distance $r$ from that edge's tail. Probability is at most $C s^2 a(r)\le Cb^2\le1/2$ by choosing $b$ small. This reads only sites within $2r$ of the center. It applies on the torus in a local lift. This local test comes from [Kuang's fixed proof](https://github.com/fykuang02/open-problem/blob/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91516/README.md).

For each retained $L$ tile the torus by axis-aligned cells with integer side lengths between $L$ and $2L$, using half-open intervals. Mark a cell if a matched edge-simple segment in the $2L$ sup neighborhood of the cell starts in the cell, ends at sup distance $L$ from its start and stays within Euclidean distance $s$ of some affine line. Use lattice endpoints and linear interpolation. The number of steps is unrestricted. This event is local to the $3L$ neighborhood.

Its probability is at most
$$
C(1+L/s)^6\exp(-cL/r). \tag{3}
$$
Project both endpoints onto the line and round the projections to a mesh of spacing $s$ in each coordinate. The projected segment has length at least $L-2s$. The interpolated path projects onto a set covering that segment by continuity. All points of the rounded segment are therefore within $2s$ of path points. In the middle half of the rounded segment choose deterministically at least $cL/r$ points spaced $10r$ apart and round to lattice centers. They have disjoint radius-$2r$ test neighborhoods, also modulo $N$. Each cube of radius $4s$ contains a visited vertex, with the final endpoint still farther than $r+4s+1$ from the cube center. The outward test must succeed, since after the visit the matched path exits the cube and continues far enough before repeating an edge. A union bound over rounded endpoints proves (3). Since $L/s\le C_bKD\sqrt M$ and $D\ge q$, increasing $K$ makes (3) arbitrarily small uniformly.

With failure probability at most $C\exp(-cN/L)$, every corner-connected set of at least $N/(3L)$ cells has fewer than half marked. A connected set of size $m$ can be listed by a tree traversal, giving at most $C(N/L)^3 26^{2m}$ possibilities. From any specified half of its cells one can greedily choose $cm$ cells with disjoint test neighborhoods by bounded packing. The resulting probability factor overwhelms this count and the $2^m$ choices of the specified subset. Summing over $m$ gives the bound. The retained $L$ are distinct powers of two, so by increasing $B$ the total failure probability is below $1/4$.

Fix a common realization with these properties and a winding circuit as above. For $h=1$ and every retained $h=L$, let $n_h$ count cells containing a vertex of this circuit, using unit cubes when $h=1$. Put $Y_h=n_h h/N$. We have $Y_1\le48 U(R)$ and $Y_h\ge1/2$ since a winding coordinate covers a whole circle. The visited cells form a corner-connected set. Thus at least half the visited cells at each retained $L$ are unmarked.

## 2. Spatial flatness down to a chosen resolution

For a rectifiable curve $\Gamma$ in three dimensions use the necessary half of the Jones–Okikiolu traveling salesman theorem
$$
\sum_{Q\ {\rm dyadic}}\beta_\Gamma(3Q)^2\,\ell(Q)
 \le C\,\mathcal H^1(\Gamma),
\qquad
\beta_\Gamma(U)=\inf_{\ell\ {\rm line}}\sup_{x\in\Gamma\cap U}
\frac{\operatorname{dist}(x,\ell)}{\operatorname{diam} U}. \tag{4}
$$
The summand for an empty intersection is zero. Here $\ell(Q)$ denotes side length. The dyadic formulation is recalled in Krandel, Theorem 1.2.

Fix $h$ among the resolutions above. There is a connected polygonal network $\Gamma_h$ in $\mathbb R^3$ of length at most $C n_h h$ containing the centers of every lifted visited $h$-cell meeting $[-N,2N]^3$. To see this, lift the periodic visited-cell graph and keep cells meeting $[-3N,4N]^3$. It has $O(n_h)$ vertices. Each component meeting the smaller box via one of its cells has at least $c N/h$ vertices. Indeed any such cell contains a lifted circuit vertex, from which following the winding circuit repeatedly must eventually leave the larger box. Adjacent centers are at most $C h$ apart. Join a spanning tree in each relevant component and link these trees at cost $O(N)$ per tree. This gives the claimed network, which can also be parametrized by a finite walk along doubled edges.

At any retained $L\ge h$ with $s\ge 10h$, take an unmarked visited cell and choose a visited vertex in its lift in $[0,N)^3$. Follow the circuit until first reaching sup distance $L$ from this vertex. This happens within one lap, giving a matched edge-simple segment. No affine line can come within $s$ of every vertex of the segment, since its tube is convex and the cell is unmarked. The centers of the corresponding lifted $h$-cells lie in $\Gamma_h$ within $2\sqrt3 h$ of those vertices. Hence they cannot all lie in a tube of radius $s/2$.

Use a dyadic cube $Q$ of side $8L$ containing the chosen vertex. Its triple contains those centers and $Q$ itself meets $\Gamma_h$ or has a neighboring center just outside. If the version of (4) is restricted to $Q$ meeting $\Gamma_h$, choose $Q$ to contain the lifted $h$-cell center of the starting vertex instead. The triple still contains all the centers since $L+4\sqrt3 h<8L$. Thus $\beta_{\Gamma_h}(3Q)\ge c s/L$. Each such $Q$ is used $O(1)$ times by packing of the $L$-cells. Different retained $L$ use different dyadic side lengths. Summing (4) and using $s^2/L^2\ge c w$ gives
$$
\sum_{L\ge h,\ s\ge10h}wY_L\le C Y_h. \tag{5}
$$
The resolutions omitted in (5) do not require a separation factor between selected scales. First, $Y_L\le C Y_h$ for $L\ge h$. A spanning tree of visited $h$-cell centers on the torus has length $O(n_h h)$ and passes within $2\sqrt3 h$ of each visited vertex. Cover its doubled traversal by $O(1+n_h h/L)$ balls of radius $L$, each meeting only boundedly many $L$-cells even after enlargement by $2\sqrt3 h$. Use $n_h h\ge N/2$ to absorb the additive one. Second, $s<10h$ implies $w\le C(h/L)^2$ by the definitions. These latter weights sum to a constant over distinct dyadic $L\ge h$. Consequently
$$
\sum_{L\ge h} wY_L\le C Y_h \qquad\text{for every tested }h. \tag{6}
$$

## 3. Multiplication across resolutions

Order retained sizes from largest to smallest, $L_1>\cdots>L_m$, and set $S_0=1$, $S_i=1+\sum_{j\le i}w_jY_{L_j}$. Equation (6) at $h=L_i$ and $Y_{L_i}\ge1/2$ give $S_{i-1}\le C Y_{L_i}$. Thus
$$
S_i\ge (1+w_i/C)S_{i-1}.
$$
At $h=1$, (6) gives $S_m\le C U(R)$. Taking logarithms proves (1) for the retained weights, since $0<w_i\le1$. Restoring the tied scales and the bounded discarded sums proves the full claim.

The argument needs no numerical input. The group weight bound follows from the geometric series with ratio $1/4$. In (6) the corresponding series for omitted scales uses the same ratio, independently of the number of resolutions.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091516/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15274)

[Proposal #15274](https://github.com/OpenRSI-Foundation/physics-commons/issues/15274), [Brisbourne and Grenfell, Theorem B](https://hexagonmath.org/pdf/2612.06625v1), and [Kuang #16092](https://github.com/OpenRSI-Foundation/physics-commons/issues/16092), [fixed proof](https://github.com/fykuang02/open-problem/blob/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91516/README.md) for the seam argument and local escape tests. The geometric input is the Jones–Okikiolu theorem, as recalled by [Krandel, Theorem 1.2](https://arxiv.org/pdf/2107.07017#page=3).

## Prior work on this problem

Feng-Yuan Kuang [#16092](https://github.com/OpenRSI-Foundation/physics-commons/issues/16092) bounded the number of dyadic scales with $F\le M$ by $O(M^4\log^2(2M))$. The weighted estimate here reduces this to $O(M\log^3 M)$.
