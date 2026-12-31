# PC-91573 · Reflection is forced for every equilateral Newtonian five-body central configuration

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Must five positive Newtonian masses forming an equilateral central configuration have a reflection symmetry?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091573/)

**Full solution**

Yes, including self-crossing cycles. In the complementary cycle ordering $z_i=q_{2i}$ with indices modulo five, one can choose the initial vertex and orientation so that the reflection acts by $i\mapsto 2-i$. It fixes one body and preserves both pairs of exchanged masses. A finite interval proof covers all shapes and positive mass vectors without any lower bound on separation or on a mass.

This is a computer-assisted proof with a standalone integer verifier. Three small boxes survive global exclusion. The proof shows that reversing the labels sends any solution in one of them to another solution of two equations on an injectivity rectangle, which forces coincidence. No numerical approximation to an exact central configuration is assumed.

## 1. Reduction to two real parameters

The answer is **yes**. This is a computer-assisted proof. The accompanying verifier uses only integers and the integer square root. Sections 2–5 specify all its exclusion and uniqueness tests.

Index the given unit cycle by $\mathbb Z/5$ and order the same points by $z_i=q_{2i}$, relabeling the masses likewise. Put
$$
 e_i=z_{i+1}-z_i,\quad d_i=|e_i|,\quad D_i=[e_{i-1},e_i],
 \qquad [a,b]=a_1b_2-a_2b_1 .
$$
Thus $|z_{i+2}-z_i|=1$. Choose the starting point and direction so that $r=d_0$ is minimal and $d_1\le d_4$. These choices allow ties.

We have $0<r\le(1+\sqrt5)/2<13/8$. Indeed if $y_i$ are the unit edges of the original cycle, the diagonals have lengths $|y_i+y_{i+1}|$ up to order. The sequence $y$ has zero sum. On its four nonconstant Fourier modes the squared multipliers of the sum with the cyclic shift are $2+2\cos(2\pi l/5)\le(3+\sqrt5)/2$, proving the bound on the minimum by averaging. Also $d_1\ge \max(r,1-r)\ge 1/2$. Each $d_i\le2$.

Normalize by an isometry so that $z_0=(0,0),z_1=(r,0)$ and the ordinate of $z_2$ is nonnegative. Use $0\le x\le1$, with $h,j,k$ independently equal to $\pm1$. The entire chart is
$$
 \begin{aligned}
 z_2&=(X,Y)=\left(h\frac{1-x^2}{1+x^2},\frac{2x}{1+x^2}\right),\\
 z_3&=(r/2,H),\qquad H=\tfrac j2\sqrt{4-r^2},\\
 d_1^2&=1+r(r-2X),\qquad G=\frac{k\sqrt{4-d_1^2}}{2d_1},\\
 z_4&=(r+U,V),\qquad U=(X-r)/2-YG,\quad V=Y/2+(X-r)G.
 \end{aligned}                                                    \tag{1}
$$
Indeed $z_3$ is at unit distance from $z_0,z_1$, and $z_4$ from $z_1,z_2$. In particular $U^2+V^2=1$, $d_4^2=1+r(r+2U)$ and $U+X\ge0$ by $d_4\ge d_1$. The chart includes tangencies and makes no assumption concerning crossings or convexity.

## 2. Necessary equations free of the masses

Set $s_i=1-d_i^{-3}$ and $V_i=m_{i+1}s_i e_i-m_{i-1}s_{i-1}e_{i-1}$. The acceleration is $c-z_i-V_i$, since the other two distances are one. Thus $V_i=(1-\lambda)(c-z_i)$. Wedge $V_i-V_{i+1}$ with $e_i$ to obtain
$$
 m_{i-1}s_{i-1}D_i=m_{i+2}s_{i+1}D_{i+1}.                     \tag{2}
$$
The factors multiplying the masses must have identical signs, including simultaneous zero.

For each $i$ put $(u,v,w,t)=(i+1,i+2,i+3,i+4)$ modulo five and $g=z_v-z_i$. Wedge $V_i-V_v$ with $g$. This gives
$$
 0=m_u(s_i-s_u)D_u-m_t s_t[e_t,g]-m_w s_v[e_v,g].
$$
By (2), $m_t s_wD_w=m_u s_uD_v$ and $m_w s_wD_t=m_u s_iD_i$. Multiply the last displayed equation by $s_wD_wD_t$ and use these identities. Dividing only by $m_u>0$ yields
$$
 (s_i-s_u)s_wD_uD_wD_t
 -s_us_tD_vD_t[e_t,g]
 -s_is_vD_iD_w[e_v,g]=0.                                     \tag{3}
$$
This remains necessary when any $s$ or $D$ vanishes. Only necessity will be used.

## 3. Regularized expressions, including near collisions

To avoid divisions by small distances write $s_i=r^{a_i} n_i/b_i$ where
$$
 a=(-3,1,0,0,1),\qquad b=(1,d_1^3,d_2^3,d_3^3,d_4^3).
$$
Take $n_0=r^3-1$, $n_i=b_i-1$ for $i=2,3$ and
$$
 n_1=(r-2X)\frac{d_1^2+d_1+1}{d_1+1},\qquad
 n_4=(r+2U)\frac{d_4^2+d_4+1}{d_4+1}.
$$
This follows by factoring $d^3-1$ via $d^2-1$. Write $\bar D=(V,Y,D_2,D_3,D_4)$, so $D_0=rV,D_1=rY$. Set $\bar e_0=(1,0)$ and $\bar e_i=e_i$ otherwise. In (2) the sign test now compares $n_{i-1}\bar D_i$ and $n_{i+1}\bar D_{i+1}$.

Multiply (3) by $\prod b_l$ and factor out $r^{p_i}$, $p=(-2,-1,-1,-1,-2)$. Denote the resulting expression by $E_i$. For clarity define
$$
 \begin{aligned}
 C&=(r^{a_i-\rho}n_i b_u-r^{a_u-\rho}n_u b_i)n_w b_t b_v\bar D_u\bar D_w\bar D_t,
 \qquad\rho=\min(a_i,a_u),\\
 A&=n_u n_t b_i b_v b_w\bar D_v\bar D_t[\bar e_t,g],\\
 B&=n_i n_v b_u b_t b_w\bar D_i\bar D_w[\bar e_v,g].
 \end{aligned}
$$
Then $E_i=r^{c_i}C-r^{f_i}A-r^{l_i}B$, with exponents
$$
 \begin{array}{c|ccc}
 i& c_i& f_i& l_i\\\hline
 0&0&4&0\\
 1&3&0&3\\
 2&0&3&3\\
 3&3&3&0\\
 4&0&0&4
 \end{array}
$$
The verifier also derives the powers of all four monomials directly. Every admissible solution has $E_i=0$. These scaled expressions are evaluated on intervals reaching all the way down to $r=0$.

Two additional tests avoid loss of information when a second diagonal tends to zero. They are used only on boxes with $r\le1/8$.

* For $i=1$, $A$ contains $D_3=[e_2,e_3]$. If $H+Y>0$ set $q=(X+r/2)/(H+Y)$. From $H^2-Y^2=X^2-r^2/4$ we get $e_2=(r/2-X)(1,-q)$. In $A$ replace $D_3$ by $V-H+q(U+r/2)$ and call the result $L$. Thus $A=(r/2-X)L$. If $|q|\le1$, then $|r/2-X|\ge d_2/2\ge r/2$. Since $A=r^3(C-B)$ is required, necessarily $L^2\le [2r^2(C-B)]^2$.
* For $i=3$, $B$ contains $D_3$. If $V+H>0$ put $q=(r/2-U)/(V+H)$. Now $e_3=(U+r/2)(1,q)$. Replacing $D_3$ in $B$ by $(r/2-X)q-(H-Y)$ gives $L$ such that $B=(U+r/2)L$. If $|q|\le1$, $|U+r/2|\ge d_3/2\ge r/2$. Since $B=r^3(C-A)$, necessarily $L^2\le [2r^2(C-A)]^2$.

Both tests only divide out powers of $r$ for actual configurations, which have $r>0$. Their final inequalities can exclude an entire box meeting the collision boundary.

## 4. A local certificate of reflection

Consider the reversal $z'_i=z_{2-i}$ followed by normalization as in (1). On every surviving box the verifier checks $h=1$, $j=k$, $Y>0$, $d_1<2$ and $1-rX>0$. The new triangle $(z_2,z_1,z_0)$ has negative orientation before normalization, so the normalizing isometry reverses orientation. The new parameters are
$$
 r'=d_1,\qquad X'=\frac{1-rX}{d_1},\qquad
 Y'=\frac{rY}{d_1},\qquad x'=\frac{rY}{d_1+1-rX}.
$$
Indeed the dot product and unsigned area of the first two vectors from $z_2$ are $1-rX$ and $rY$. The new sign $h'$ is positive. The new $j'$ equals $k$ because the signed area after orientation reversal is $[e_1,z_4-z_2]=Gd_1^2$. Similarly $k'=j$ because the signed area at the new second vertex, using the vectors to the new third and fifth vertices, is $rH$. Hence the signs are unchanged.

Both parameter pairs must solve (3), hence $E_i=0$ in the same chart. The primed configuration need not satisfy the minimum-diagonal convention. Take the rectangular hull of the starting box and the enclosure of its primed image. Evaluate the interval gradients of $E_1,E_0$ on this entire hull, without any ordering or feasibility clipping. On each such hull the interval determinant excludes zero. This implies injectivity of $(E_1,E_0)$ there. Indeed for any two points the difference of outputs is the average Jacobian on their joining segment times the difference of inputs. Each entry of the average belongs to its interval, so this average matrix is nonsingular. Therefore $(r',x')=(r,x)$.

The orientation-reversing isometry consequently realizes $z_{2-i}\mapsto z_i$ for all $i$. It fixes $z_1$, so is a line reflection. The verifier also checks that all $n_i,\bar D_i$ avoid zero on the starting box. Equation (2) thus fixes the ratios of the masses with index difference three, which connect all five indices. Normalization makes the mass vector unique. The reflected and relabeled masses solve the same equations on the same points, so $m_{2-i}=m_i$.

## 5. Finite covering and reproducibility

Run `python3 verify.py` with Python 3.8 or later. The file needs no inputs. All enclosures have endpoints on the grid $2^{-70}\mathbb Z$, using arbitrary precision integers, floor and ceiling after products or reciprocals, and the integer square root with one extra grid unit for upper bounds. Intervals are closed. No floating-point comparisons occur.

For each of the eight choices of signs, start with $[0,13/8]\times[0,1]$. Test a rectangle as follows.

1. Use (1) and the necessary distance bounds of Section 1. In this test only, intersect the enclosure of $d_1^2$ with $[1/4,4]$ and with the lower bound from $r^2$. Reject boxes violating a distance bound or the ordering, the sign rule (2), the two optional inequalities of Section 3, or a necessary equality $E_i=0$ as certified by interval evaluation.
2. From depth nine onward, also test each $E_i$ by its midpoint enclosure plus the interval gradient on the full rectangle paired with the displacement interval. This follows by integration along segments. For this purpose and for the final determinant tests, the code propagates the function value and two partial derivatives by the elementary sum, product, quotient and square root rules. It uses no feasibility clipping during differentiation. If strict positivity for a square root is unavailable, this optional midpoint exclusion is skipped.
3. Quarter remaining boxes by bisecting both coordinates through depth 18, counting the initial depth as zero. At depth 18 every remaining box must pass Section 4. A failure of the mass, sign or injectivity checks there stops the verifier.

The full run visits 18,724 boxes. In sign order $+++,\ ++-,\ +-+,\ +--,\ -++,\ -+-,\ --+,\ ---$ the numbers surviving at depth 18 are $1,0,0,2,0,0,0,0$. The following are outward-rounded summaries of the three hulls and determinant enclosures, with rows $(E_1,E_0)$. The attached output gives more digits. The determinant was computed on the original interval hulls before rounding this table.

| Signs | $r$ | $x$ | Determinant |
|---|---|---|---|
| $+++$ | $[0.61802,0.61804]$ | $[0.32491,0.32493]$ | $[-0.000700,-0.000691]$ |
| $+--$ | $[1.61803,1.61804]$ | $[0.72653,0.72656]$ | $[-3445,-1995]$ |
| $+--$ | $[0.52426,0.52428]$ | $[0.15392,0.15393]$ | $[41,43]$ |

The argument needs no existence assumption for a root in any box. Every physical solution must lie in the covering, and on each surviving box every such solution has the required reflection.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091573/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15739)

Y. Deng and M. Hampton, [Equilateral Chains and Cyclic Central Configurations of the Planar 5-body Problem](https://arxiv.org/pdf/2112.06755), in particular the Laura–Andoyer equations and Conjecture 1. M. Álvarez-Ramírez, A. Gasull and J. Llibre, [On the equilateral pentagonal central configurations](https://arxiv.org/pdf/2204.03808), for the classification under a symmetry assumption. The argument here proves the symmetry and handles crossing cycles directly.
