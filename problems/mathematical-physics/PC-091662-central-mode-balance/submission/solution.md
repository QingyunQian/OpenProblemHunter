# PC-91662 · Peak balance and a quantitative diagonal tangent for every high-p second mode of a square

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the second mode of a square with a nonlinear gradient energy switch its nodal line from a midline to a diagonal at p = 2?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091662/)

**Partial result**

With the larger absolute peak normalized to one, the smaller is at least $1-C\sqrt{\log(p)/p}$. At the center every oriented limiting mode has the same linear tangent, normal to a diagonal. In scaled coordinates normal and parallel to that diagonal all nearby zeros satisfy $|t|\le C(y^2+(\log p)/p)$ and every small transverse section crosses this band in a zero.

The choice of square symmetry can depend on the mode. A finite-p interface may bend or branch within the band. Exact straightness and the global conjecture remain open.

## A finite-exponent theorem at the packing endpoint

Write $R=1/(2+\sqrt2)$ and move the origin to the square center. Use distances in units of $R$, so the new square has side $s=2+\sqrt2$. Set $\eta=(\log p)/p$. Normalize any second mode by its absolute maximum and choose its sign so that $\max u=1$, $\min u=-B$, $0<B\le1$. For all sufficiently large $p$, after a symmetry of the square, there is a fixed diagonal unit vector $e$ such that, in coordinates $x=t e+y e^\perp$,

* all positive and negative global extrema lie within $C\eta$ of $e,-e$, respectively,
* $1-B\le C\sqrt\eta$,
* in a fixed neighborhood of the origin,
$$
 |u(t,y)-t|\le C(y^2+\eta+|t|\sqrt\eta),\qquad
 u(t,y)=0\ \Longrightarrow\ |t|\le C(y^2+\eta).
$$

Each line of sufficiently small fixed $y$ has a zero in that band. Thus every oriented uniform limit is differentiable at the center with gradient $e$, and its central nodal set has the predicted diagonal tangent. On any shrinking length scale $\ell$ with $\eta=o(\ell)$, the profiles $u(\ell t,\ell y)/\ell$ converge locally uniformly to $t$. No initial shape or regularity of the nodal line is assumed.

### Near-sharp slope estimates

Let $\lambda=R^p\lambda_2(p)$ be the eigenvalue in these coordinates. The two unit cones $(1-|x\mp e|)_+$ are admissible in the square and have disjoint interiors of support. By the second variational characterization their normalized span gives
$$
 \lambda\le (p+1)(p+2)/2
$$
by radial integration. This test and the qualitative two-ball characterization at infinity are background results. For each of $v=u_+$ and $v=u_-/B$ (nonnegative parts), testing the eigen-equation with the corresponding sign part gives
$\|\nabla v\|_p\le (s^2\lambda)^{1/p}\le1+C\eta$.
Both are nontrivial since this is the second level.

For either zero extension one has, on bounded sets,
$$
 |v(x)-v(z)|\le |x-z|+C\eta. \tag{1}
$$
Indeed, let $d=|x-z|>0$. Average the broken path from $x$ to $z$ through a point chosen uniformly in the disk of radius $d/p$ at their midpoint. Each leg has length at most $d(1/2+1/p)$. At fraction $r$ from its fixed endpoint the point is uniform on a disk of radius $rd/p$. By Hölder and integration in $r$ the bound is
$$
 d^{1-2/p}(1+2/p)(p^2/\pi)^{1/p}(1-2/p)^{-1}\|\nabla v\|_p .
$$
Apply first to smooth functions and approximate in $W^{1,p}$, using continuity of point evaluation for $p>2$. Concavity gives $d^{1-2/p}\le d+2/p$ as required.

### Packing stability and the nodal band

Around any maximizer of either $v$ there is an open ball of radius $1-C\eta$ lying entirely in its sign set by (1). The centers of an opposite pair must therefore lie in a concentric square of side $\sqrt2+O(\eta)$ with separation at least $2-O(\eta)$. Each squared Cartesian coordinate difference is at most $2+O(\eta)$, so each is also at least $2-O(\eta)$. This places the centers within $O(\eta)$ of opposite corners of the square of side $\sqrt2$. Keeping one center fixed and varying its partner proves the assertion for all choices.

In particular $u_+\ge 1-|x-e|-C\eta$. Also $u_-/B$ vanishes on the ball at $e$ of radius $1-C\eta$ (enlarge $C$ as necessary). Applying (1) from the nearest point of its closure gives
$$
 u_-/B\le (|x-e|-1+C\eta)_++C\eta .
$$
The same estimates hold exchanging the two normalized signs and reversing $e$. Locally $|x\mp e|\le1\mp t+C y^2$. Consequently in a fixed small box
$$
 \max(t,Bt)-C(y^2+\eta)\le u(t,y)
 \le \max(t,Bt)+C(y^2+\eta).                   \tag{2}
$$
For precision, the lower bound follows separately for $t\ge0$ from the positive lower bound (the negative part is at most the error there) and for $t<0$ from the negative upper bound. For $t<0$ the negative lower bound gives $u\le Bt+C(y^2+\eta)$, and for $t\ge0$ the positive upper bound gives $u\le t+C(y^2+\eta)$. In particular $|u(0,0)|\le C\eta$. Independently of $B$, the strict signs for $t>C(y^2+\eta)$ and $t<-C(y^2+\eta)$ follow from the two inner balls. Continuity gives the crossing assertion.

### Transmission across the center

Separate normalization alone could allow a kink in the signed limit. Put $\delta=1-B$ and $m=(1+B)/2$. For $\delta>0$ use
$$
 \phi(t,y)=mt+t^2-(C+1)y^2
$$
with $C$ as in (2). On the boundary of $|t|,|y|\le c\delta$, for any sufficiently small fixed $c>0$,
$$
 u-\phi\ge \delta |t|/2-t^2+y^2-C\eta
 \ge c^2\delta^2-C\eta .
$$
If $c^2\delta^2>2C\eta$ there is an interior minimum. A vertical translate of $\phi$ then touches $u$ from below.

Take $c$ small in terms of $C$ alone. Throughout the box $|\nabla\phi|\ge1/3$ and $D^2\phi[\xi,\xi]\ge1$ for $\xi=\nabla\phi/|\nabla\phi|$, since the horizontal derivative starts at $m\ge1/2$ and the transverse derivative is $O_C(c)$. By (2) we can also ensure $|u|\le1/6$ for large $p$. At the touching point the weak equation implies
$$
 -|\nabla\phi|^{p-2}\big(\Delta\phi+(p-2)D^2\phi[\xi,\xi]\big)
 \ge\lambda |u|^{p-2}u .
$$
To see this directly, if the inequality failed one could subtract a small positive multiple of squared distance from the touching point, preserve the strict reverse inequality on a small ball with the continuous right side fixed, and raise the test function slightly while keeping it below $u$ on the boundary. Testing the difference with the positive part of the raised function minus $u$ contradicts monotonicity of the flux.

The bracket is at least $p/2$ for sufficiently large $p$. After division by $|\nabla\phi|^{p-2}$ the right side is bounded below by $-\lambda 2^{2-p}/6$, impossible by the polynomial eigenvalue bound. Therefore $\delta^2\le 2C\eta/c^2$, proving peak balance and, by (2), the profile estimate.

The central crossing result persists in oriented uniform limits by the same two ball lower bounds and peak balance. Such subsequential limits exist by the unsimplified path estimate, which gives a common Hölder bound for large $p$. The tangent assertion concerns all central zeros of the limiting function, with zeros approaching the center in both tangential directions. The estimate does not count branches or force straightness at fixed $p$.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091662/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16478)

[Kawohl, §5(b)](https://www.mi.uni-koeln.de/mi/Forschung/Kawohl/kawohl/variationsPLap.pdf) for the question. [Bobkov and Parini, §5](https://arxiv.org/pdf/1706.07282) and [Juutinen and Lindqvist](https://users.jyu.fi/~peanju/preprints/higher.pdf) for the variational levels and the two-ball limit. The quantitative estimates below are proved directly.

## Prior work on this problem

[Denis Titov, #17062](https://github.com/OpenRSI-Foundation/physics-commons/issues/17062) treats the Cheeger endpoint, the boundary angle and straight chords, and gives crossing restrictions including a two-cone test at large p. I use that test but allow arbitrary nodal geometry. The new estimates link the two peak heights through the nonlinear equation and control the central profile and zero set.
