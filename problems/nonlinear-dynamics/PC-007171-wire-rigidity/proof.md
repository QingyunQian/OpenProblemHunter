# An alternative Fourier proof of a special case of wire rigidity in #7109

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Theorem 1.3, pinned proof of PC-8125 #7109](https://github.com/wwwbxy123/physics-commons-solutions/blob/8bcde928b0a58609227c07c55625ba8272fa5ded/pc-8125/proof.md#L82) already implies this conclusion. It requires only $C^2$ proximity for an individual smooth nice wire in three dimensions and allows all orbits locally maximizing, which includes total integrability. The present $C^{60}$ neighborhood may be shrunk to lie inside that neighborhood. I claim no extra rigidity case and identify no gap in that theorem. The contribution here is a shorter Fourier argument in the more restrictive setting.

**Theorem.** In a sufficiently small $C^{60}$ neighborhood of the unit circle among smooth parametrized wires in $\mathbb R^3$, the only totally integrable wire billiards are round circles, up to similarity and reparametrization.

This excludes all sufficiently close individual wires, including deformations flat in their deformation parameter. It leaves open the existence of a distant example in PC-7171. The obstruction is three-dimensional. For a vector of two independent normal heights, a complex Fourier coefficient can have zero bilinear square without vanishing.

### Normalization and rational leaves

By a small similarity and angular reparametrization write the wire as
$$
\gamma(t)=((1+h(t))\cos t,(1+h(t))\sin t,z(t))
$$
with both functions real, small in $C^{60}$ and their Fourier modes $0,\pm1$ zero. Indeed, scale and the two in-plane translations span those radial modes at the circle. Vertical translation and two tilts span those vertical modes. The finite-dimensional implicit function theorem imposes the six real conditions, since the polar angle of the planar projection is a diffeomorphism for a close wire.

Use chord length $L(t,t')$ for $0<t'-t<2\pi$. The generating function and twist property are as in [Bialy, Mironov and Tabachnikov, Section 2](https://arxiv.org/pdf/1905.13617). The neighborhood consists of nice wires. For example the projected curve is strictly convex, and the mixed derivative of $L$ stays positive away from the diagonal by continuity. Near either end the arc-length expansion $L(s,s+d)=d-\kappa(s)^2d^3/24+O(d^4)$ for $d>0$ gives the positive mixed derivative $\kappa^2d/4+O(d^2)$ uniformly.

We detail a consequence of total integrability. By Birkhoff's invariant graph theorem each essential invariant circle is a Lipschitz graph in the twist coordinates (angle and conjugate momentum $-L_1$). The graphs are ordered. They vary continuously in the uniform topology when indexed by their value on one fiber. Indeed the monotone limits from either side coincide with the given graph, since any strict gap on another fiber would contain a leaf intermediate on the indexing fiber. Uniformity follows from monotone convergence to a continuous limit. The same argument applies to the boundary graphs. Thus the induced increasing circle lifts vary continuously, are strictly ordered by the twist, and have limiting rotation numbers zero and one in turns, using the natural next-angle lift.

Every rational rotation $k/q\in(0,1)$ therefore occurs. On such a leaf the induced lift $F$ satisfies $F^q(t)=t+2\pi k$ everywhere. To verify this, a periodic point exists by the rotation number. If at some other point the difference were positive, every slightly lower leaf would have a negative difference at the periodic point and a positive one at the other point. Thus an open band of leaves has rotation $k/q$ and contains an open set of points nonperiodic on their leaves. These points cannot be recurrent, since the $q$-th iterate on a rational circle converges forward to fixed points on each complementary interval. This contradicts recurrence for the finite preserved twist area on a closed subband. The negative case uses upper leaves.

Consequently there is a stationary inscribed $q$-gon of winding $k$ through **every** starting angle $t$, with constant perimeter as $t$ varies. In fact the vertices are Lipschitz in $t$ by graph regularity on a compact leaf. Differentiating the perimeter almost everywhere gives zero by the chord reflection equations. This argument includes repetitions when $(q,k)>1$.

### Quantitative expansion of the action

For Fourier coefficients in the convention $e^{ijt}$ set
$$
X=\max_{j\ge2}j^3|h_j|,\quad Y=\max_{j\ge2}j^3|z_j|,\quad B=X+Y^2.
$$
They control the corresponding $C^1$ norms by absolute summation. Also $j^{60}(|h_j|+|z_j|)\le\varepsilon$ for an arbitrarily small neighborhood. The constants below are absolute and independent of both rational labels.

Put $S(a)=2\sin(a/2)$ for $0<a<2\pi$. Squaring the length gives
$$
L(t,t+a)^2=S(a)^2(1+h(t))(1+h(t+a))
 +(h(t)-h(t+a))^2+(z(t)-z(t+a))^2.
$$
Since the differences of either height are bounded by its $C^1$ norm times a constant times $S$, expansion gives
$$
L=S+\frac S2(h(t)+h(t+a))+
\frac{(z(t)-z(t+a))^2}{2S}+O(S B^2).
\tag{1}
$$
Moreover $\|L-S\|_{C^1}\le C B$ in the two endpoint variables. To see the derivative bound directly, the squared lengths differ by $O(S^2B)$ and their first derivatives by $O(S B)$, while $L\asymp S$.

Set $a=2\pi k/q$. For the actual periodic polygon through $t$, let its consecutive lifted increments be $a_i$. Their mean is $a$. The stationary equations and derivative bound show that adjacent $\cos(a_i/2)$ differ by at most $C B$, hence every one differs from $\cos(a/2)$ by at most $CqB$. On any interval from $a$ to $b\in[0,2\pi]$, the average of $\sin(x/2)$ is at least $\sin(a/2)/2$ by concavity. Since $\sin(a/2)\gtrsim1/q$, it follows that
$$
|a_i-a|\le C q^2 B,\qquad |t_i-(t+ia)|\le C q^3 B.
$$
The circle part of the mean perimeter changes by $O(q^4B^2)$ on replacing this polygon by its regular angle grid, because the linear corrections sum to zero. The $L-S$ part changes by at most $Cq^3 B^2$ by its derivative bound. The grid's mean perimeter therefore differs from a constant by at most $Cq^4 B^2$ uniformly in $t$.

Take its Fourier coefficient at frequency $q$. The grid average keeps this coefficient unchanged. Formula (1) gives, after multiplying by $2S$,
$$
\left|2S(a)^2 h_q+
 \sum_{j\in\mathbb Z} z_j z_{q-j}(2-2\cos(ja))\right|\le Cq^4B^2 .
\tag{2}
$$
The same inequality holds trivially at $k=0$ by the displayed polynomial expression.

### Eliminating the heights

First take $k=1$ in the unmultiplied expansion. The vertical term is bounded by $C S Y^2$, whence $|h_q|\le C(Y^2+q^5 B^2)$. If $X>0$, take its maximizing index $q$ and use $q^{57}X\le\varepsilon$. Then
$$
X\le C q^8(Y^2+X^2),\quad
X\le C q^8Y^2,\quad X^{1+8/57}\le C\varepsilon^{8/57}Y^2.
$$
The middle step absorbs $C q^8 X^2$ by smallness. Hence $B\le C Y^{114/65}$ for $0<Y\le1$, and $Y=0$ already forces $X=0$.

Suppose $Y>0$ and let $m\ge2$ maximize $m^3|z_m|$. Set $q=2m$. Take the discrete Fourier coefficient at index $m$ over $k=0,\ldots,q-1$ in (2), meaning the coefficient of the expression inside the modulus. The radial term has frequencies only $0,\pm1$ and disappears. The two cosine frequencies coincide modulo $2m$ at index $m$, yielding
$$
\left|\sum_{j\equiv m\bmod 2m} z_j z_{2m-j}\right|\le C m^4 B^2.
$$
Its central term $z_m^2$ has modulus $Y^2/m^6$. All other terms together have modulus at most
$$
\frac{Y^2}{m^6}\,2\sum_{l\ge1}\frac1{(2l-1)^3(2l+1)^3}
 <\frac{Y^2}{2m^6},
$$
using $\sum_{j\ge3}j^{-3}\le 3^{-3}+\int_3^\infty x^{-3}dx$. Thus
$$
Y^2\le C m^{10}B^2
\le C\varepsilon^{10/57}Y^{228/65-10/57}.
$$
The last exponent exceeds two, contradicting smallness. Both heights vanish, proving the theorem.
