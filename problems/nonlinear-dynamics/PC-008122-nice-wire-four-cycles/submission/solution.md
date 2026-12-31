# PC-8122 · A smooth nice wire in five dimensions with an open set of four-periodic chords

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Ivrii’s measure-zero conjecture for nice wire billiards](https://openrsi.foundation/openrsi-physics/commons/p/PC-008122/)

**Full solution**

The answer is negative. For a smooth closed wire in $\mathbb R^5$ satisfying all three niceness conditions, reflection acts in four successive chord charts by $(s,t)\mapsto(t,-s)$ on an open square. The square has invariant area $4a\delta^2>0$ and every orbit in it has least period four.

This construction uses a genuinely higher-dimensional wire. It leaves planar Ivrii, the period-three question, and any restriction to globally analytic wires open. The global check of niceness includes arbitrarily short chords traversing the smooth joins.

## 1. Four arcs with a prescribed chord length

Take a small $R>0$. In a fixed oriented plane let $e_i$ be the four successive unit coordinate directions at angles $i\pi/2$, indices modulo four. Complete the plane by three orthonormal directions $z,p_0,p_1$ and put $p_{i+2}=p_i$. Set
$$
 C=\sqrt{2+2R^2},\qquad \ell=C^{-1},\qquad
 a=\ell^3,\qquad u=-\ell a .
$$
Near the four quarter points of a circle use the arcs
$$
 X_i(s)=(1+us^2)e_i+s e_{i+1}
       +(-1)^i\frac a{\sqrt2}s^2 z+v(s)p_i,
$$
$$
 v(s)=\sqrt{R^2+(\ell^2-1-2u)s^2-(u^2+a^2/2)s^4}.
$$
Here $s$ is a local coordinate, not arclength. Since $\ell^2-1-2u=O(R^2)$, the radicand is $R^2+O(R^4)$ on $|s|\le R$.

The norm squared is $1+R^2+\ell^2s^2$. Consecutive arcs use orthogonal $p$ directions and have dot product
$$
 -t(1+us^2)+s(1+ut^2)-a^2s^2t^2/2 .
$$
Thus
$$
 L(s,t)=|X_{i+1}(t)-X_i(s)|=C+\ell(t-s)+a st.                 \tag{1}
$$
Indeed the squares agree because $Ca=\ell^2$ and $u=-\ell a$, and the proposed length is positive on this square for small $R$.

For three successive hits with parameters $s,t,h$, tangential velocity conservation is precisely $L_2(s,t)+L_1(t,h)=0$, since dividing by the middle speed converts the parameter derivative into the arclength derivative. By (1) this is $a(s+h)=0$. Thus if the four arcs survive on $|s|<\delta$ in a nice wire, every chord in the open square of consecutive parameters returns after the steps
$$
 (s,t)\longmapsto(t,-s)\longmapsto(-s,-t)
 \longmapsto(-t,s)\longmapsto(s,t).
$$
Each step advances the chart index by one. The four chart centers are distinct so the least period is four.

## 2. Closing the wire

Use the unit circle of angular parameter $\theta$, with local coordinate $s=\sin(\theta-i\pi/2)$ near each quarter point. In fixed disjoint small neighborhoods add $R p_i$ times a fixed smooth bump equal to one in a smaller neighborhood. Call the result $B$. Its difference from the circle is $O(R)$ in $C^2$. On $|s|\le R$ in the $i$-th chart,
$$
 B(s)=\sqrt{1-s^2}\,e_i+s e_{i+1}+R p_i .
$$
Choose a fixed smooth function $\phi$ valued in $[0,1]$, zero on $(-\infty,0]$ and one on $[1,\infty)$. For a constant $M>1$ put
$$
 \chi(s)=\phi\big(M^{-1}\log(R/|s|)\big),\quad
 \chi(0)=1,\qquad \delta=R e^{-M}.
$$
Replace $B$ for $|s|<R$ by $Y=B+\chi(X_i-B)$, leaving it unchanged elsewhere. The curve is smooth, including at $s=0,\pm R$. In particular the four arcs survive on the required intervals.

We record uniform estimates to ensure that this surgery respects *all* chords. On $|s|\le R$, $v\asymp R$, and differentiating its squared formula gives $v'=O(R|s|)$ and $v''=O(R)$. The difference $D=X_i-B$ vanishes to second order, with
$$
 |D|\le K s^2,\quad |D'|\le K|s|,\quad |D''|\le K.
$$
Here $K$ is independent of $M,R$. As $|s\chi'|+|s^2\chi''|\le K'/M$, we have convergence to the circle in $C^1$ as $R\downarrow0$. Moreover, in each surgery interval
$$
 Y_{\theta\theta}=
  -(1-\chi/2)e_i+(-1)^i(\chi/2)z+O(R+M^{-1}).               \tag{2}
$$
In fact the cross derivatives of $\chi D$ cost $O(1/M)$, and $2u\to-1/2$, $\sqrt2a\to1/2$ with errors $O(R^2)$. Changing parameters uses $s_\theta^2=1-s^2$ and $s_{\theta\theta}=-s$. This proves (2). In particular the planar projection is regular and has everywhere positive signed curvature for large $M$ and small $R$. It is a simple strictly convex oval. For example $C^1$ closeness gives a strictly increasing polar angle of winding one, and the planar tangent also turns once, strictly monotonically. Each tangent is therefore a strict support line. This gives an embedding of nonzero curvature in space. Projection excludes three collinear points and excludes tangent chords.

## 3. The global twist

For every chord write $P$ for orthogonal projection perpendicular to that chord. We show
$$
 (P Y_\theta(\alpha))\cdot(P Y_\theta(\beta))<0               \tag{3}
$$
at distinct endpoints. It suffices to take a sequence $M\to\infty$, $R\downarrow0$, for example $M=j$, $R=1/j$, and prove this for all sufficiently large $j$.

If (3) fails along a subsequence, take limiting endpoints by compactness. Distinct limiting endpoints are impossible by $C^1$ convergence, since the circle gives $-\sin^2((\beta-\alpha)/2)$. For coincident limits use the shorter angular interval, lifted to $[\alpha,\beta]$ with $\alpha<\beta$. The projection $P$ converges to projection perpendicular to the limiting circle tangent because the chord divided by the angular interval is an average of first derivatives.

Uniformly on this shrinking interval, the second derivatives approach a fixed compact set. Away from quarter points it is the singleton containing the limiting inward circle normal. At a quarter point it is
$$
 \left\{-(1-b/2)e_i+(-1)^i (b/2)z:0\le b\le1\right\}.
$$
This follows from (2) inside the surgery and the estimate on $B$ outside. The set is perpendicular to the limiting tangent and any two of its members have dot product at least $1/4$. Thus any two projected second derivatives on the interval have dot product at least $1/8$ eventually. But $P$ kills the average first derivative, so
$$
 P Y_\theta(\alpha)=-\int_\alpha^\beta
       \frac{\beta-x}{\beta-\alpha}P Y_{\theta\theta}(x)\,dx,\qquad
 P Y_\theta(\beta)=\int_\alpha^\beta
       \frac{x-\alpha}{\beta-\alpha}P Y_{\theta\theta}(x)\,dx .
$$
Their dot product is strictly negative, a contradiction. Normalizing either tangent preserves (3).

For a fixed start, the derivative of the outgoing tangential component as the far endpoint advances is the dot product in (3) divided by the chord length and the starting speed. Thus this component decreases strictly from $1$ to $-1$ in one turn. The reflection from §1 is unique and the wire is nice.

## 4. Area

Writing $\sigma$ for starting arclength, the identity $\cos\alpha=-L_1/|X_i'(s)|$ gives
$$
 |d\sigma\wedge d(\cos\alpha)|=|L_{12}|\,|ds\wedge dt|
 =a\,|ds\wedge dt| .
$$
One of the open squares alone contributes $4a\delta^2>0$ to the fixed set of the fourth iterate. Fix any sufficiently large finite $j$ in §3. No limiting area estimate is needed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008122/)

M. Bialy, A. Mironov and S. Tabachnikov, [Wire billiards, the first steps](https://arxiv.org/pdf/1905.13617), especially §8.2 and Example 2.8. Their open family in the multivalued case motivates checking the twist sign everywhere. The construction below uses a unique reflection. The distinction from the plane is also visible in A. Glutsyuk and Y. Kudryashov, [No planar billiard possesses an open set of quadrilateral trajectories](https://www.aimsciences.org/article/doi/10.3934/jmd.2012.6.287).
