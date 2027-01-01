# PC-6469 · A two-spin entropy bound for Grey Galaxies and exclusion of thin AdS rings at arbitrary radius

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can ring horizons change the microcanonical Grey Galaxy phase diagram in AdS₅?](https://openrsi.foundation/openrsi-physics/commons/p/PC-006469/)

**Partial result**

Write $D=E-J_1-J_2>0$ for the scaled excess with nonnegative spins. For $J_1\ge4D^2/\pi$, a rank-two or rank-four Grey Galaxy at the same charges has scaled entropy at least $4\pi D\sqrt{a_0}/(3+a_0)$, where $8D/\pi=a_0(3+a_0)/(1-a_0)$. This bound is attained on the singly spinning edge of this construction. The leading thin-ring branch lies strictly below it at every ring radius for the explicit thinness range below. The comparison allows co-rotating null radiation and the transverse spin of a local Kerr string. The core comparison uses the corrected slope bound a′ ≥ −2b/(1+b²).

The limit of small transverse thickness is distinct from small total charges. The comparison includes arbitrarily large radii in the model. The finite inequality can separately test exact or numerical ring data with controlled errors.

Set the AdS radius to one. All energies, spins and entropies below include a factor $G_5$. Orient the axes so both spins are nonnegative. Use the leading Grey Galaxy rules of [Bajaj et al.](https://arxiv.org/pdf/2412.06904), §§2–3. Appendix A.2 of that work already treats small rings. Here the entropy test is formulated at fixed two-spin charges, and the thin-string application allows arbitrary circumference. The gas contributes equal energy and total spin, and zero entropy in these scaled units at leading order. Each occupied plane has core angular velocity one.

## A test independent of the competing geometry

Suppose
$$
 D=E-J_1-J_2>0,\qquad J_1\ge 4D^2/\pi.
$$
Then some candidate Grey Galaxy at these charges has entropy
$$
 S_{\rm GG}\ \ge\ S_0(D)=\frac{4\pi D\sqrt{a_0}}{3+a_0},
 \qquad \frac{8D}{\pi}=\frac{a_0(3+a_0)}{1-a_0},\qquad 0<a_0<1.                 \tag{1}
$$
No ordering of $J_1,J_2$ is needed. Thus any ring, Saturn or dressed object with these charges and entropy below (1) loses in this leading comparison, irrespective of its angular velocities.

To prove this, take Kerr–AdS core parameters $0\le b\le a<1$, $a>0$, $r_+^2=a$. Define
$$
 W=\frac2{1+a}+\frac{1-b}{1+b},\qquad
 C=\frac{\pi(1+a)(a+b^2)}{8(1-a)(1-b^2)} .
$$
The horizon equation gives $m=(1+a)^2(a+b^2)/2$. The nonrotating-at-infinity charges and area law give
$$
 D_c=CW,\quad j_1=\frac{2aC}{1-a^2},\quad j_2=\frac{2bC}{1-b^2},\quad
 S_c=\frac{4\pi C\sqrt a}{1+a}.
$$
Here $\Omega_1=1,\ \Omega_2=b(1+a)/(a+b^2)\le1$, and $T=\sqrt a(1+a)/(2\pi(a+b^2))>0$. This is the outer horizon since the radial mass function $(1+x)(x+a^2)(x+b^2)/(2x)$ is strictly convex for $x>0$ and has positive derivative at $x=a$.

Follow the curve $D_c=D$ from $b=0$ to $b=a$. Indeed, at fixed $b$,
$$
 \partial_a\log D_c\ge\frac1{a+b^2}+\frac1{1-a}
$$
since $W\ge2/(1+a)$. Also $D_c(b,b)=\pi b(3-b)/(8(1-b)^2)$ increases from zero to infinity. Thus for $0\le b\le b_*$, where $D_c(b_*,b_*)=D$, there is exactly one $a=a(b)\ge b$ and $a(0)=a_0$.

The core's first spin fits throughout because
$$
 \frac{j_1}{D^2}=\frac{16a(1-b^2)}{\pi(1+a)^2(a+b^2)W^2}\le\frac4\pi .
$$
Its second spin increases strictly. In fact
$$
 \partial_b\log D_c\le \frac{2b}{a+b^2}+\frac{2b}{1-b^2},\qquad
 a'(b)\ge-\frac{2b(1-a^2)}{1-b^4}\ge-\frac{2b}{1+b^2}\ge-1 .
$$
The ratio of the displayed derivative bounds contains the factor $(1+a)/(1+b^2)$ from combining the two terms in each sum. Explicitly the numerator bound is $2b(1+a)/[(a+b^2)(1-b^2)]$ and the denominator lower bound is $(1+b^2)/[(a+b^2)(1-a)]$. Use $a\ge b$ in the second inequality and $(1-b)^2\ge0$ in the last. The derivative estimate follows by dividing the two bounds when $\partial_b\log D_c$ is positive, and is automatic otherwise. Differentiating $j_2/D=2b/((1-b^2)W)$ for $b>0$ gives
$$
 \frac{d}{db}\log(j_2/D)
 =\frac1b+\frac{2b}{1-b^2}+\frac{2}{(1+b)^2W}
 +\frac{2a'}{(1+a)^2 W}>0 ,
$$
using $2/((1+a)^2 W)\le1/(1+a)$. The first law along the curve reads
$T\,dS_c=(1-\Omega_2)\,dj_2$. Its minimum entropy is therefore at $b=0$, exactly (1).

If $J_2\le j_2(b_*)$, choose the point where $j_2=J_2$ and put $J_1-j_1$ into gas in the first plane. Otherwise choose the endpoint and put both spin surpluses into gas. In each case the energy matches by $D_c=D$. In particular this is an attainable lower bound in the proposed thermodynamics, with equality in this construction at $J_2=0$.

## Application to large as well as small circumferences

Write $R>0$ for the ring radius, $x=R^2$ and $\mu$ for the local four-dimensional Kerr mass parameter of its string. Work at leading order in thickness. For zero transverse spin the following formulas are precisely [Caldarelli, Emparan and Rodríguez](https://arxiv.org/pdf/0806.1954), Eqs. (2.12)–(2.15), with $d=5,\ r_0=2\mu$. Include a transverse spin fraction $0\le z\le1$ in the local string model. Then
$$
 \begin{aligned}
 E_r&=3\pi\mu R(1+x)^{3/2},&
 J_{1r}&=\pi\mu R^2\sqrt{(2+3x)(1+3x)},\\
 J_{2r}&=2\pi R\sqrt{2+3x}\,\mu^2 z,&
 S_r&=4\pi^2 R\sqrt{2+3x}\,\mu^2(1+\sqrt{1-z^2}).
 \end{aligned}                                                    \tag{2}
$$
To specify the approximation, use a product of Kerr with a straight line in the comoving frame. Its rest energy and longitudinal tension per length are $\mu$ and $\mu/2$ in scaled units, independent of spin. Indeed the $1/r$ coefficients of $g_{tt},g_{zz}$ are $2\mu,0$, unchanged from the Schwarzschild string. The transverse angular momentum and entropy per length are the Kerr values $\mu^2z$ and $2\pi\mu^2(1+\sqrt{1-z^2})$. With boost factor $g$, the orthonormal energy and longitudinal stress are $\mu(g^2+1)/2,\mu(g^2-2)/2$. Circular balance sets their stress-to-energy ratio to $R\,\partial_R\log\sqrt{1+R^2}=x/(1+x)$, so $g^2=2+3x$. Integrating around $2\pi R$ gives (2), using the static redshift for energy and factor $g$ for the two comoving currents. The second rotation fixes the ring pointwise and rotates its normal two-plane. We retain its intrinsic spin charge but omit finite-size corrections to the monopole relations. The extremal endpoint is the formal continuous limit of these formulas.

**Within (2), every $R$ and $z$ obey strict entropy exclusion if**
$$
             \mu<1/30,\qquad \mu/R<1/200 .                           \tag{3}
$$
Arbitrary co-rotating gas increments $(\delta E,\delta J_1,\delta J_2)=(u+v,u,v)$ with $u,v\ge0$ and subleading entropy are allowed on the competitor. We need not assume such a dressed ring is actually in equilibrium.

For the proof let $B=\pi\mu R\sqrt{1+x}$. Then
$$
 \tfrac32 B\le E_r-J_{1r}\le3B .
$$
Indeed $J_{1r}/B$ lies between $3x$ and $3x+3/2$, directly by squaring. Since $J_{2r}/B\le2\sqrt3\mu$, (3) gives $B\le D\le3B$. The gas leaves $D$ unchanged. Now
$$
 \frac{J_1}{D^2}\ge\frac{\sqrt2}{9\pi\mu}>\frac4\pi,\qquad
 \frac{S_r}{D}\le 8\pi\sqrt3\,\mu .
$$
The first bound uses $(2+3x)(1+3x)\ge2(1+x)^2$. By (1), $S_0/D\ge\pi\sqrt{a_0}$. For $a_0\le1/2$ one has $D\le\pi a_0$, hence $a_0\ge\mu R>192\mu^2$. For $a_0>1/2$ the same strict inequality $a_0>192\mu^2$ follows from $\mu<1/30$. This proves $S_r<S_0$ in both cases.

The argument is uniform in radius **in the leading model**. In particular it includes $R\gg1$ and scaled energies far above unity. It compares entropies directly even as the known thin-ring angular velocity approaches one. Conditions (3) are sufficient inequalities for (2), not error estimates for exact solutions. At large $R$ the subtraction $E-J_1$ can magnify errors. For other geometries or finite thickness, one may apply (1) to the actual charges and entropy with controlled uncertainties. No such control for arbitrary thick rings or interacting Saturns is assumed here.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006469/)

[Bajaj et al.](https://arxiv.org/pdf/2412.06904), §§2–3 and Appendix A.2, for spherical thermodynamics and the Grey Galaxy prescription. [Caldarelli, Emparan and Rodríguez](https://arxiv.org/pdf/0806.1954), Eqs. (2.12)–(2.18), for thin AdS rings, including the already known superluminal angular velocity. [Figueras and Tunyasuvunakool](https://arxiv.org/pdf/1412.5680) study finite-thickness rings numerically. The new comparison is at matched charges against Grey Galaxies and uses neither an instability argument nor bare Kerr as comparator.
