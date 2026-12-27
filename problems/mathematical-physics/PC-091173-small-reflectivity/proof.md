# The longest echo at low reflectivity comes from two exact caps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For the problem of [Zhang and Cui, #10593](https://github.com/OpenRSI-Foundation/physics-commons/issues/10593), write $s_q=\min s(a)$ at prescribed mean $q$, with the units and probability measure of the question. Let $S=\tfrac12\log(2/q)$.

**Theorem.** For every sufficiently small positive $q$, every optimizer equals, up to null sets,
$$
 a(x)={\bf1}_{\{|x\cdot e|\ge1-q\}}
$$
for some unit vector $e$. In particular the unrestricted and axial minima coincide on an entire interval adjacent to zero, with uniqueness up to rotation. Moreover
$$
 s_q=S+\tfrac14 q(S-1)-\frac{32\sqrt2}{45\pi}S q^{3/2}
         +O(S^2q^2).
$$
The all-budget question between this interval and the regime treated by the proposers remains open.

## Starting point

We use the [proposers' fixed note, ``5, 6, 10 and 17](https://github.com/DelicateNorman/spherical-room-coatings/blob/4debcb7a76495c3fbc26691a7cc2d6462510898d/proof.md). It supplies attainment, evenness of every optimizer, the threshold condition and $s_q=S+o(1)$. It gives concentration in *fixed* polar neighborhoods. Here we localize the entire support at the shrinking scale $\sqrt q$ and prove rotational invariance by an estimate on differences. A pointwise monotone rearrangement is problematic because the near-end term in the even kernel has a cusp of the opposite sign.

Identify antipodes, using the pushforward area probability $\sigma_P$ on the projective plane. A ball of projective chord radius $r\le\sqrt2$ has mass $r^2/2$. Write $d(x,y)=\min(|x-y|,|x+y|)$, a metric on this quotient. Put $s=s_q$, $\beta=e^{-2s}\sim q/2$, and
$$
 k(r)=\exp[-s(2-\sqrt{4-r^2})]+\beta e^{sr},
 \quad d\mu=a\,d\sigma_P/q,\quad \lambda=2\beta/q .
$$
There is a continuous positive $u$, normalized by $\max u=1$, with
$$
 \lambda u(x)=\int k(d(x,y))u(y)\,d\mu(y).
 \tag{1}
$$
Indeed use the positive eigenfunction of the integral equation with weight $a$ inside the integral. Simplicity gives evenness. Pair the two lifts of $y$ and multiply by $2\beta/q$. The threshold rule is $a=1$ on $u>\alpha$, $a=0$ on $u<\alpha$. It follows by testing the optimizing Rayleigh inequality with the same $u$ while varying the coating towards an arbitrary competitor of mean $q$, then taking the first variation. In particular $\sigma_P\{u>\alpha\}\le q\le\sigma_P\{u\ge\alpha\}$.

## 1. From concentration to a support bound

Uniformly on $[0,\sqrt2]$, for constants independent of small $q$, put $D(r)=\min(sr^2,1)$. Then
$$
 1-C D(r)\le k(r)\le 1+Cq-cD(r),\qquad c>0 .
 \tag{2}
$$
Indeed the deficit of the first exponential is comparable to $D$ by rationalizing the square root. The second term is $O(q)$ for $r\le1/s$ and bounded by $\exp[-(2-\sqrt2)s]=o(1/s)$ elsewhere, where $D\ge1/s$. Also $\lambda\ge1-Csq$: at this same $s$ the pair of opposite caps, or a single projective ball of radius $\sqrt{2q}$, has normalized spectral radius at most $\lambda$ by optimality. Its constant Rayleigh trial and (2) give the lower estimate.

Let $x_0$ maximize $u$. In (1) at $x_0$, use first $u\le1$ and then $k\le 1+Cq$. This gives
$$
 \int D(d(x_0,y))\,d\mu(y)+\int(1-u)\,d\mu\le Csq.
$$
For $d(x,x_0)\le2\sqrt q$, (2) and the truncated squared triangle inequality $D(d(x,y))\le2D(d(x,x_0))+2D(d(x_0,y))$ give $u(x)\ge1-Csq$ since $\lambda\le1+Cq$. This neighborhood has mass $2q$, so $\alpha\ge1-Csq$. Conversely at every point with $u(x)\ge\alpha$ the upper bound (2) implies $\int D(d(x,y))\,d\mu(y)\le Csq$. The same triangle inequality now gives $D(d(x,x_0))\le Csq$. Since $sq\to0$,
$$
 \{u\ge\alpha\}\subset B(x_0,C\sqrt q).
 \tag{3}
$$

## 2. Centering removes the angular term

Lift the neighborhood in (3) to the sphere at $x_0$. Use the same letters for the lifted data. Set $b=\int yu(y)\,d\mu(y)$ and $e=b/|b|$. We have $|b|=1-O(sq)$ by (3) and the integral bound on $1-u$, and $|e-x_0|=O(\sqrt q)$. On a ball of geodesic radius $A\sqrt q$ about $e$, choose $A$ fixed sufficiently large to contain (3) with room to spare and $A>4$. Distances between lifts here are the ordinary chords. Uniformly for $r\le2A\sqrt q$,
$$
 k(r)=1+\beta-sr^2/4+E(r),\quad
 \|E\|_\infty=O(s^2q^2+s q^{3/2})=o(sq),\quad
 \operatorname{Lip} E=O(s^2 q^{3/2}+s q)=o(s\sqrt q).
 \tag{4}
$$
These follow by Taylor's formula for the first exponential and $\beta s e^{2As\sqrt q}=O(sq)$ for the derivative of the second. The Lipschitz estimate allows the cusp at zero.

With polar angle $\theta$ from $e$ equation (1) becomes
$$
 \lambda u(x)=C_0+\tfrac s2 |b|\cos\theta+\int E(|x-y|)u(y)\,d\mu(y)
 \tag{5}
$$
for an angularly constant $C_0$. Thus every ray crosses the threshold exactly once, at $\sqrt q<\theta<2\sqrt q$ for small $q$. Here are the details. The cap $\theta\le(6/5)\sqrt q$ has projective mass less than $q$, so some threshold-or-higher point lies outside it. The cap $\theta\le(9/5)\sqrt q$ has mass greater than $q$, so some point there has $u\le\alpha$. The leading cosine differences and the $o(sq)$ bound in (4) show that the entire inner cap $\theta\le\sqrt q$ is strictly above the threshold and all points $2\sqrt q\le\theta\le A\sqrt q$ strictly below. Outside the chart use (3). On the intervening annulus (5) decreases along each ray at rate at least $c s\sqrt q$ in the finite-difference sense by the Lipschitz bound. Continuity finishes the crossing assertion. The equality set has zero area by polar integration. In particular the coating is binary.

For a rotation $R$ about $e$, write $u_R(x)=u(R^{-1}x)$ and similarly $a_R$. Let $\Delta$ be the supremum of $|u-u_R|$ on the chart. Both $C_0$ and $b$ agree for the rotated and unrotated data. The difference of the crossing radii on every ray is at most $C\Delta/(s\sqrt q)$. Integrating the area between them gives
$$
 q^{-1}\int |a-a_R|\,d\sigma_P\le C\Delta/(sq).
$$
Subtract (5) from its rotation. Only the error convolution remains. Since $0<u\le1$,
$$
 \lambda\Delta\le \|E\|_\infty\left(\Delta+C\Delta/(sq)\right).
$$
As $\lambda\to1$, (4) forces $\Delta=0$. This works for every rotation, so the unique threshold radius is constant and is fixed by the mass. This proves exact two-cap optimality.

## 3. Expansion of the optimal exponent

For this cap write $r=|X-Y|$ for independent uniform points in its northern lift. Now $1-u=O(sq)$ uniformly on the cap by (1)–(3). Integrate (1) in $x$ and divide by $\int u\,d\mu$. Replacing the resulting $u$-weighted average of $k$ by the ordinary average costs $O(s^2q^2)$, by subtracting 1 from $k$ before bounding the covariance. Hence
$$
 \lambda=1+\beta-\tfrac s4\,\mathbb E r^2+\beta s\,\mathbb E r+O(s^2q^2).
$$
The mean height is $1-q/2$, so $\mathbb E r^2=2q-q^2/2$. The area-preserving parameterization by a uniform unit disk point $w$ is
$$
 (\sqrt{2q}\sqrt{1-q|w|^2/2}\,w,\ 1-q|w|^2).
$$
Its pair distances equal $\sqrt{2q}|w-w'|(1+O(q))$ uniformly, by the Lipschitz bound on the horizontal correction and squaring the vertical difference. The planar mean distance is $128/(45\pi)$. To see this, integrate the overlap area $A(r)=2\arccos(r/2)-(r/2)\sqrt{4-r^2}$ against $2r^2/\pi$ from zero to two. Integration by parts uses $A'=-\sqrt{4-r^2}$.

Finally $\beta=q\lambda/2$ and $\lambda=e^{-2(s-S)}$. The estimates give $s-S=O(sq)$. Substitution and expansion of the logarithm give the formula in the theorem.
