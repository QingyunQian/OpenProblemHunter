# PC-6435 · A sharp first-order cone for round Bartnik fill-ins and a dipole obstruction at criticality

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Static vacuum fill-in at the critical Bartnik mean curvature](https://openrsi.foundation/openrsi-physics/commons/p/PC-006435/)

**Partial result**

For the unit round metric and $H_t=2+t h$, the sharp first-order scaling coefficient for smooth perturbations of the Euclidean ball is $-(\langle h\rangle+|\langle xh\rangle|)/2$. Every strictly smaller coefficient is realized with positive scalar curvature and exact data. A critical fill-in with a nonzero dipole must stay at least order $\sqrt t$ away from the Euclidean ball in boundary-fixed $C^2$ gauge. For vanishing dipole the unrestricted critical scale is $1-t\langle h\rangle/2+O(t^2)$.

The first-order cone for smooth deformations and the unrestricted critical value are distinguished. Pointwise positivity in the constructed metrics permits exact correction of the mean curvature error while the boundary metric stays fixed.

## 1. Results for unit round data

Let $\gamma$ be the unit round metric, $x\in S^2\subset\mathbb R^3$, and $\langle\cdot\rangle$ normalized spherical integration. Fix smooth $h$, write $a=\langle h\rangle$, $b=\langle xh\rangle$, and put $H_t=2+t h$, $t\downarrow0$. Write $\lambda_0(t)$ for Jauregui's unrestricted critical scale. Then
$$
 -\tfrac12(a+|b|)\le\liminf_{t\downarrow0}\frac{\lambda_0(t)-1}{t}
 \le\limsup_{t\downarrow0}\frac{\lambda_0(t)-1}{t}\le-\tfrac12 a.       \tag{1}
$$
The left coefficient is sharp for the following perturbative problem. Among $C^1$ families of $C^2$ metrics on the ball starting at the Euclidean metric with nonnegative scalar curvature and exact boundary data $(\gamma,\lambda(t) H_t)$, $\lambda(0)=1$, the supremum of possible $\lambda'(0)$ is $-(a+|b|)/2$. Every smaller value is realized by a smooth family with strictly positive scalar curvature for $t>0$.

If $b=0$, one has the stronger unrestricted estimate
$$
 \lambda_0(t)=1-at/2+O(t^2).
$$
If $b\ne0$ and a critical fill-in exists on a ball, its distance to Euclidean space in every boundary-fixed $C^2$ gauge is at least $c_h\sqrt t$. Thus even a pure dipole prevents a differentiable branch of critical fill-ins through the Euclidean ball.

## 2. Necessity and critical obstruction

For any small symmetric tensor $k$ with zero tangential restriction, the linearized scalar curvature $DR(k)=\partial_i\partial_j k_{ij}-\Delta\operatorname{tr} k$ and outward mean curvature satisfy, for affine $v$,
$$
 \int_B v\,DR(k)\,dx=-2\int_{S^2}v\, DH(k)\,dA.                    \tag{2}
$$
Indeed integrate twice. The interior term vanishes because $\nabla^2v=0$. In the boundary expression $(\operatorname{div} k-d\operatorname{tr}k)(\nu)=-2DH(k)-\operatorname{div}_{S^2}k(\nu,\cdot)^\top$ when $k^\top=0$. Tangential integration cancels the term involving $\nabla_{S^2}v$, and the remaining normal derivative multiplies $\operatorname{tr}_{S^2} k^\top=0$.

For a family with $\lambda'(0)=s$, the left side for its derivative is nonnegative for $v=1+e\cdot x$, $|e|\le1$. Its boundary derivative is $h+2s$. Thus $a+2s+e\cdot b\le0$, giving the claimed restriction.

For arbitrary valid fill-ins the Shi–Tam estimate gives $\lambda_0(t)\le 2/(2+ta)$. The construction below implies $\lambda_0(t)\to1$. At criticality Jauregui's theorem gives a scalar-flat metric. In any fixed boundary gauge with $g=\delta+k$ small in $C^2$, Taylor remainder estimates in (2) give
$$
 \left|\int_{S^2}v (H_g-2)\,dA\right|\le C\|k\|_{C^2}^2
$$
for $v=1,x_1,x_2,x_3$, uniformly over these metrics. With $v=e\cdot x$ in the dipole direction, the left side is $4\pi t\lambda_0(t)|b|$. This proves the lower bound after decreasing its constant to cover gauges outside the small neighborhood. The same argument works for all scalar-flat ball fill-ins with scale tending to one.

## 3. Realization of every strict direction

Fix $s$ with $a+2s<-|b|$ and write $w=h+2s$. Choose a smooth function $F$ strictly positive on the closed ball such that
$$
 \int_B F\,dx=-\pi\langle w\rangle,\qquad
 \int_B x F\,dx=-\pi b .
$$
Indeed the ratio of the prescribed vector moment to mass is strictly inside the unit ball. Allocate a small part of the mass to a positive constant, then realize the remainder by a radially symmetric bump about its required barycenter, supported inside the ball.

Solve $-\Delta u=F$ with zero Dirichlet value on the Euclidean ball. Consider the first variation
$$
 k=4u\,\delta+\mathcal L_X\delta,\qquad X|_{S^2}=-2u\,\nu.
$$
The same formula applies after adding any harmonic function to $u$ and updating $X$ by a smooth extension of the indicated boundary value. In each case $k^\top=0$, $DR(k)=8F$, and
$$
 DH(k)=4\partial_\nu u+2\Delta_{S^2}u.
$$
For the last formula the conformal term contributes $4\partial_\nu u-4u$, while the normal graph speed $-2u$ contributes $2(\Delta_{S^2}+2)u$. These are the first variations of the Euclidean conformal and normal graph mean curvatures with the outward convention.

By (2) the difference $w-DH(k)$ has no constant or first spherical harmonics. Adding a solid harmonic of degree $l$ to $u$ adds $[4l-2l(l+1)]=-2l(l-1)$ times its boundary value to $DH(k)$. Divide the remaining smooth boundary coefficients by these nonzero eigenvalues for $l\ge2$, take the harmonic extension and add it. Smoothness up to the sphere follows from rapid decay of the harmonic coefficients. We now have $DH(k)=w$ pointwise.

The metric $\delta+tk$ has exactly the prescribed boundary metric. Its mean curvature differs from $(1+st)(2+th)$ by $O(t^2)$ in every fixed smooth norm, while $R=8tF+O(t^2)$ uniformly. Correct the mean curvature exactly in a collar by adding a tangential tensor $(r-1)\chi(r) f_t(x)\gamma$ in Euclidean polar coordinates, with cutoff one near the boundary and zero near the origin. The full metric value on the sphere is unchanged. Its new mean curvature differs by precisely $|\nabla r|_{\delta+tk} f_t$ there, by the trace formula for the normal derivative of the tangential metric. Choose $f_t$ equal to the desired correction divided by this positive factor. This changes the metric in $C^2$ by $O(t^2)$, preserving positivity of scalar curvature for small $t$. This proves the realization and the left side of (1).

## 4. Zero dipole at second-order accuracy

For $b=0$ take $s=-a/2$ and $F=0$. The harmonic construction alone gives $k$ with $DH(k)=h-a$, $DR(k)=0$. Use
$$
 g_t=\delta+tk+t^2 D(1-r^2)\delta,
 \qquad \lambda(t)=1-at/2-Dt^2.
$$
The extra tensor has scalar derivative $12D$ and mean-curvature derivative $-2D$, with zero tangential restriction. The second-order mean-curvature correction needed to hit $\lambda(t)H_t$ therefore has coefficient independent of $D$. More explicitly the discrepancy is $t^2$ times a fixed smooth function plus $O_D(t^3)$. Apply the same exact collar correction. Scalar curvature becomes $t^2(12D+Q(x))+O_D(t^3)$ with $Q$ independent of $D$. Choose $D$ large, then $t$ small. This proves the stronger estimate together with the upper bound in Section 2.

For example $h=x_3$ gives $a=0$ and $|b|=1/3$, so the smooth first-order supremum is $-1/6$. The square-root obstruction applies regardless of whether the unrestricted critical scale reaches or exceeds the smooth first-order prediction. It leaves open a critical fill-in degenerating more severely or unrelated to this ball branch.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006435/)

J. Jauregui, [Fill-ins of nonnegative scalar curvature, static metrics, and quasi-local mass](https://arxiv.org/pdf/1106.4339), Proposition 5, Theorem 11, the Shi–Tam bound discussed there, and Problem 2. The argument below uses the threshold and critical staticity from that work. It constructs perturbations realizing the strict interior of the affine moment constraints.
