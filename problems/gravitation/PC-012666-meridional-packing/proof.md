# A meridional packing length for bodies meeting the axis

Assume a mean-convex boundary, with mean curvature the outward sum of principal curvatures. This is one of the boundary options in PC-12666. We give a size using only orbit lengths and meridional distances. There is no density ratio, flow, choice of enclosing surface or curvature quantity in the size. We prove
$$
 |J|\le 21\pi\,M\,\mathcal L,\qquad R=\sqrt{M\,\mathcal L}, \tag{1}
$$
where $2\pi M$ is the supremal orbit length. The meridional length $\mathcal L$ sums lengths of disjoint radial segments at a specified resolution. This choice allows several separated portions of a long body to contribute. It does not prove a bound using just the bare pole-to-pole distance.

## 1. Measuring the body

Use the closed body modulo rotations, denoted by $D$, with ordinary horizontal quotient metric $h$. Write $u=|\eta|$ for the norm of the rotation generator of period $2\pi$, and $M=\max_D u$. Principal orbits have length $2\pi u$, and they are dense. Use the effective action. The set $Z=\{u=0\}$ is nonempty. The following recipe also works when it has several components.

* Measure meridional paths with element $ds_0=(u/M)\,ds_h$ and set $\rho(p)=\operatorname{dist}_0(p,Z)$. This length is the area swept out by revolving a regular meridional path, counted with multiplicity, divided by the largest orbit length.
* Normalize once by $A=\max\{1,\sup_{p\notin Z}u(p)^2/(M\rho(p))\}$. Use $ds_*=A\,ds_0$, metric distance $d_*$ and $s(p)=A\rho(p)$. Equivalently this is the smallest constant enlargement of the path lengths satisfying $u^2\le M s$. Distances are intrinsic to the body. For distances involving the axis collapse each connected axis segment to a point, as prescribed by zero cost along it.
* At every $p\notin Z$ mark the open meridional ball centered at $p$ of radius $r(p)=s(p)/16$ in $d_*$. Set
$$
 \mathcal L=\sup\left\{\sum_{i=1}^N r(p_i):
       N<\infty,\ B_*(p_i,r(p_i))\ \text{pairwise disjoint}\right\}.
$$
Each summand is the length of the initial sixteenth of a shortest meridional path to the axis. Equivalently, arbitrarily close lengths suffice. Thus the construction measures the extent of the cross-section by a packing of meridional lengths. We give below a variant also retaining the unweighted perimeter.

The length is finite and positive. In a smooth axis collar let $x$ denote the inward meridional distance from the axis in the ordinary quotient, using boundary charts at the endpoints. In such charts $h$ is uniformly comparable with a Euclidean metric and $u$ is comparable with $x$. This follows from the smooth rotation slice, with the body's invariant boundary meeting the axis orthogonally in the quotient. Straightening that boundary preserves the comparisons. Thus $\rho$ is comparable with $x^2/M$. For the lower bound one can also integrate $u\,|du|$ along paths, since $u$ is Lipschitz. The upper bound follows by a transverse path. Away from this collar $\rho$ is bounded below by compactness. It follows that $0<A<\infty$.

For centers in $t\le x<2t$ each marked ball contains an ordinary quotient half-disk or disk of radius $c t$ for some fixed body-dependent $c>0$ and small $t$, by the same comparisons. Those smaller disks can be taken within $x<3t$. Their areas are bounded below by a constant times $t^2$, while the collar area is $O(t)$. Thus at most $O(1/t)$ disjoint balls have centers there and their total marked length is $O(t)$. The dyadic sum converges. On a compact set off the axis the radii are bounded below, giving a uniform finite count. Positivity follows from one ball. These body-dependent comparisons are used only for finiteness, never in the universal constant.

For a flat round ball of radius $b$, the meridian is a half-disk, $u=x$ is cylindrical radius, $M=b$, $\rho=x^2/(2b)$ and $A=2$. Dilation carries the complete packing rule on the unit half-disk to this one with every length multiplied by $b$. Consequently $R/b$ is the same finite positive constant for every round ball. If desired, take instead $\mathcal L'=\mathcal L+\operatorname{length}_h(\partial D)$ in (1). This equally elementary version includes the cross-section perimeter explicitly. It remains linear under dilation and increases with a uniform stretch of meridional distances at fixed $u$.

## 2. Positive curvature in the metric of swept area

Write $\mu,j,k$ for energy density, momentum density and slice extrinsic curvature. Maximality and the dominant energy condition give
$$
 R_g=16\pi\mu+|k|^2,\quad |j|\le\mu .
$$
On the principal part put $g=h+u^2(d\theta+\alpha)^2$. The circle submersion identity gives
$$
 R_g=2K_h-2u^{-1}\Delta_hu-\tfrac14 u^2 (d\alpha)_{ab}(d\alpha)^{ab}.
$$
Indeed the horizontal sectional curvature is $K_h-3u^2(d\alpha)_{12}^2/4$ in an orthonormal frame, and the sum of the two mixed sectional curvatures is $-u^{-1}\Delta_h u+u^2(d\alpha)_{12}^2/2$. No integrability of horizontal planes is required. The quotient approach is related to [Reiris, §2.2](https://arxiv.org/abs/1406.6938) and [Khuri–Xie](https://arxiv.org/abs/1610.04892).

Let $h_*=(Au/M)^2h$. The conformal Gauss curvature formula yields
$$
 K_*\,dA_*=(K_h-\Delta_h\log u)dA_h
 \ \ge\ (8\pi\mu+|\nabla_h\log u|^2)dA_h . \tag{2}
$$
Along the nonaxial side of the boundary its outward geodesic curvature in $h_*$ is
$$
 \kappa_*=\frac{M}{Au}(\kappa_h+\partial_n\log u)
 =\frac{M}{Au} H\ge0,
$$
with $\kappa_h=\langle\nabla_T n,T\rangle_h$. The two terms are exactly the horizontal and orbital contributions to $H$. In particular the side is locally convex in the new metric. Integrating first over the orbits gives
$$
 |J|\le2\pi\int_D u^2\mu\,dA_h
       \le\tfrac14\int_{D\setminus Z}u^2 K_*\,dA_* . \tag{3}
$$
The integral here is over the smooth interior part. Axes and exceptional orbits have zero volume in the initial slice. We will bound (3) on balls never reaching the degenerate axis.

## 3. A local total curvature estimate

We need the estimate
$$
 \int_{B_*(p,5r(p))\cap D_{\rm reg}} K_*\,dA_*\le4\pi . \tag{4}
$$

First consider a smooth surface without boundary. For a relatively compact geodesic ball whose concentric ball of twice the radius stays in a region of nonnegative curvature, the integral of curvature on the smaller ball is at most $4\pi$. Indeed if $L(t)$ is the length of the distance circle and $F(t)=\int_{B(t)} K$, the integrated Fiala inequality gives
$$
 0\le L(T)\le 2\pi T-\int_0^T F(t)\,dt .
$$
Here balls are connected and have Euler characteristic at most one since they are proper domains. For the cut-locus qualification see [Bérard–Castillon, §2, (2.1) and the following paragraph](https://arxiv.org/pdf/1111.5928). The length is the difference of an absolutely continuous and a nondecreasing function, so singular variation only improves the upper bound. One can use regular radii tending to $T$. The result follows from monotonicity of $F$ up to twice the radius. The inequality is local on a relatively compact ball, by extending the smooth metric outside a slightly larger neighborhood to a complete surface with an end. In our application the missing axis provides room for that end.

Here are details allowing convex sides and quotient singularities in this application. Double the nonaxial quotient across the body's side. Folding shows that distances in one copy are unchanged. The ball of radius $12r(p)$ about $p$ in the double stays a positive distance from the axis, since $s(p)=16r(p)$. Work on a compact neighborhood of this ball missing the axis. The following elementary smooth approximations suffice.

* Near a smooth seam use Fermi coordinates with metric $dt^2+a(t,y)^2dy^2$, $t\ge0$ inward. Nonnegative curvature gives $a_{tt}\le0$, and convexity gives $a_t(0,y)\le0$. The even extension is concave in $t$. Convolving in $t$ with a symmetric positive mollifier preserves concavity, hence nonnegative curvature. Use a fixed transverse cutoff for the interpolation to the original metric away from the seam. There the error tends to zero smoothly. Along each seam the same normal coordinate and boundary arclength may be used. The metrics converge uniformly and smoothly off the seam.
* For an oriented three-dimensional slice the only possible off-axis interior quotient singularities are isolated cyclic cones. Indeed a finite stabilizer acts by rotations on the normal two-plane, and a nontrivial rotation cannot preserve an outward normal on the side. In an isothermal chart upstairs its metric is $e^{2\lambda(w)}|dw|^2$ with the cyclic action by rotations (a holomorphic finite action is linearized by averaging a coordinate against the character of its derivative). In $z=w^k$ downstairs the log factor is $\lambda(w)-\log k-(1-1/k)\log|z|$. It is superharmonic as a distribution by (2), with an additional nonnegative mass for its negative Laplacian at zero. Mollify it in the plane and interpolate on a fixed annulus as above. The curvature stays nonnegative except for errors tending uniformly to zero on the interpolation annulus. Distances converge as well. Indeed the smoothed lengths have density bounded by $C |z|^{1/k-1}$ by averaging the logarithm, so the diameter of a disk of coordinate radius $\delta$ is uniformly $O(\delta^{1/k})$. Outside such disks convergence is smooth.
* If nonorientable initial slices are allowed, take the orientation double cover with the lifted rotation action and use its meridional length in the recipe (one copy suffices when already oriented). The action lifts canonically on orientations, still with period $2\pi$. The lifted integral of the absolute momentum contraction counts the original twice. For a disconnected lifted body apply the construction on each component and sum the lengths. This removes any mirror stabilizers without weakening the stated universal constant.

For explicit control of the limit, on the smoothed double the negative curvature integral throughout the neighborhood is $o(1)$ by the description above. Extend beyond it arbitrarily as a complete smooth surface. The balls of radius $T=11r(p)$ stay in the neighborhood for sufficiently fine approximations, by distance convergence and the margin. In the integrated Fiala inequality the positive curvature integral on $B(T/2)$ is then at most $4\pi+o(1)$, by discarding at most $o(1)$ of negative curvature in each $F(t)$. Every compact subset of the smooth part of the original $5r(p)$ ball eventually lies in those balls of radius $T/2$. Smooth convergence there and exhaustion prove (4). In particular this argument charges no artificial seam or cone curvature to the matter.

## 4. Summation

Apply the elementary five-times covering lemma to the family of all marked balls. A countable disjoint subfamily $B_i=B_*(p_i,r_i)$ covers the off-axis quotient after enlargement by five. For example, proceed through decreasing dyadic radius classes and retain a maximal disjoint family in each class avoiding those already retained. A discarded ball meets a retained ball of at least half its radius and is contained in its fivefold enlargement. The radii are bounded above and the quotient is separable.

For $q\in5B_i$, the distance to the axis is 1-Lipschitz, hence
$$
 u(q)^2\le M s(q)\le M(16r_i+5r_i)=21M r_i.
$$
Combining this with (3), (4) and the definition by finite packings,
$$
 |J|\le\tfrac14\sum_i 21M r_i\,4\pi
 \le21\pi M\mathcal L .
$$
This proves (1). The argument does not use the absence of an apparent horizon, so the mean-convex class in the question is included without any further horizon hypothesis. The resolution in this length shrinks at the axis. This is what allows the estimate to remain finite there even though the unweighted total conformal curvature need not be finite.
