# A cut-conjugate cylinder counterexample for the four-dimensional causal-set wave operator

## A cylinder with a quartic degeneracy

The general assertion is **false**. Use the ultrastatic metric
$$
 -dt^2+dz^2+dx^2+\frac{du^2}{1+x^2},\qquad u\bmod 2\pi,
$$
on $\mathbb R^3\times S^1$. The spatial metric is complete (on every bounded $x$ range it is uniformly comparable to a product), hence the spacetime is globally hyperbolic. Take the observation event at zero. Take a nonnegative smooth bump supported sufficiently close to $(-\pi,0,0,\pi)$ and positive there. In that order the coordinates are $(t,z,x,u)$. We will show that the contribution cannot even stay bounded. The support misses the observation event. Any fixed part bounded away from the cone on the timelike side gives exponential decay.

Write $K(X)=e^{-X}(1-9X+8X^2-4X^3/3)$. For the volume $V$ of the diamond set
$$
 I(\rho)=\int_{J^-}\phi K(\rho V)\,d{\rm vol},\qquad
 Z(p)=\int_{J^-}\phi V^{-p}\,d{\rm vol}.
$$
If $\rho^{3/2}I(\rho)$ stayed bounded then the Mellin transform of $I$ would be holomorphic for $0<{\rm Re}\,p<3/2$. Initially for $0<{\rm Re}\,p<1/2$, by absolute convergence proved below, this transform is
$$
 \Gamma(p) P(p) Z(p),\qquad
 P(p)=-\tfrac13(p-1)(2p-1)(2p-3).
$$
We prove that the continuation of $Z$ from the initial strip has a nonzero divergence of order $(9/7-p)^{-1}$ as real $p\uparrow9/7$. Since $P(9/7)=22/343$, this contradicts boundedness. No inverse Mellin asymptotic theorem is needed.

## Reductions and endpoint coordinates

A boost in $(t,z)$ reduces the interval to one with time separation $T=\sqrt{t^2-z^2}$ and zero $z$ separation. Integrating the boost parameter into the test function adds only a smooth factor positive at the marked point. Write $b$ for endpoint $x$, and $\ell=\pi-a$, $a\ge0$, for the shorter absolute lifted angular displacement. Treat the two sides of $\pi$ separately. The other relevant lift has displacement $\pi+a$. We first work entirely in the covering space.

Write $D(\ell,b)$ for the squared surface distance from $(0,0)$ to $(b,\ell)$. On the parameter interval $[0,1]$ use paths $(X,U)$ with these endpoints. Denote the $L^2$ norm by $\|\cdot\|$. For fixed $X$ the minimizing longitude is
$$
 U_X(s)=\ell\,\frac{\int_0^s(1+X^2)\,dv}{1+\|X\|^2}.
$$
The exact energy is
$$
 E=\|X'\|^2+\frac{\ell^2}{1+\|X\|^2}
 +\int_0^1\frac{(U'-U_X')^2}{1+X^2}\,ds .
$$
Its minimum is $D$. At $(\pi,0)$, the Dirichlet inequality $\|X'\|^2\ge\pi^2\|X\|^2$ gives the unique minimizer $X=0$, with a zero second variation in the direction $e(s)=\sqrt2\sin\pi s$ and positive quartic term. This is a conjugate endpoint. The opposite lift gives a second minimizing ray. Since the minimum increases strictly with positive $\ell$ by the energy formula, compactness and continuity exclude further lifts nearby. All minimizing paths in either relevant lift approach the central lifted path as the endpoints approach the marked point, by compactness of minimizing geodesics with bounded speed.

For $\ell\le\pi$, the minimizer satisfies
$$
 X_*(s)=b\sin(Ls)/\sin L,\quad L=\ell/(1+\|X_*\|^2)\le\pi .
$$
These equations follow by first variation, with $X_*=0$ understood at the central point. For $b\ne0$ the right expression for $X_*$ grows in absolute value at interior $s$ with $L\in(0,\pi)$ since $v\cot v$ decreases. Thus $L$ is unique. Put
$$
 m=\langle X_*,e\rangle,\quad \delta=1-L^2/\pi^2,\quad h=\delta+4m^2,\quad v=m/\sqrt h .
$$
Integration by parts gives $b=\pi m\delta/\sqrt2$. Write $X_*=m e_L$ with $e_L$ smooth up to $L=\pi$, $e_\pi=e$ and $W(L)=\|e_L\|^2$. Then
$$
 a=\pi-L(1+m^2 W(L)),\qquad
 da\,db=\frac{\pi^2}{2\sqrt2}h^{3/2}(1+O(h))\,dh\,dv
$$
in absolute Jacobian. Indeed the leading Jacobian in $(\delta,m)$ is $\pi^2(\delta+4m^2)/(2\sqrt2)$. The condition $a\ge0$ becomes $|v|\le 1/\sqrt6+O(h)$ since $a/\pi=h(1/2-3v^2)+O(h^2)$. Throughout we can shrink the neighborhood. In particular $\delta/h$ stays bounded below by a positive constant. The point $h=0$ itself has measure zero. Write
$$
 \tau=T^2-D(\ell,b),\qquad r=\tau/(\pi^2 h^2).
$$
The time Jacobian $1/(2T)$ is regular. Denote the single shorter-lift diamond volume by $V_-$.

## The rescaled volume

The following three facts control both integration limits. For $0<h\ll1$ and small positive $\tau$, write $V_-=h^{7/2}F_{h,v}(r)$.

1. At each fixed $r>0$ and interior limiting $v$,
$$
 F_{h,v}(r)\longrightarrow C_0 F_v(r),\quad
 F_v(r)=\int_{\mathbb R}(r-z^2-4vz^3-z^4)_+^{3/2}\,dz ,
 \qquad C_0>0
$$
where $C_0$ is independent of $v$.
2. Near $r=0$, $F_{h,v}(r)=r^2(A_{h,v}+B_{h,v}r+O(r^2))$ with uniform remainder, $A$ uniformly positive and $A,B$ bounded. They converge to the corresponding coefficients of the stated limit. For $|v|$ near the two limiting ends, the coefficients have bounded derivatives in $v$ and $h\partial_h$ also on a slightly extended parameter domain.
3. $F_{h,v}(r)\ge c r^{7/4}$ for $r\ge1$, and it is bounded below on each closed positive bounded $r$ range, uniformly for small $h$.

Here are details of the volume estimates, including the endpoints of the geodesic parameter. For each intermediate point $Y$ on the covering surface let $d_1,d_2$ be its two surface distances from the endpoints. Then
$$
 V_-=\tfrac12\int_0^1 ds\int d{\rm area}(Y)
 \left(T^2-\frac{d_1^2}{s}-\frac{d_2^2}{1-s}\right)_+ . \tag{1}
$$
Indeed for full spatial distances $R_1,R_2$, the allowed time length $(T-R_1-R_2)_+$ is the integral of
$\pi^{-1}(T^2-R_1^2/s-R_2^2/(1-s))_+^{1/2}/\sqrt{s(1-s)}$.
To check this, factor the quadratic numerator between its two roots $\alpha,\beta$ in $(0,1)$ and integrate $\sqrt{(s-\alpha)(\beta-s)}/[s(1-s)]$ by the cosine substitution. The result is $\pi(1-\sqrt{\alpha\beta}-\sqrt{(1-\alpha)(1-\beta)})$. When $T<R_1+R_2$ the integrand vanishes. Integrating the free spatial $z$ coordinate gives (1). The sum of squared distances with these weights is exactly the minimum of $E$ pinned at $Y$ at time $s$, by constant-speed parametrization on both pieces.

For $\xi=X-X_*$, $N=1+\|X\|^2$, there is the exact difference
$$
 E-D=\|\xi'\|^2-L^2\|\xi\|^2+
 \frac{L^2}{N}(\|X\|^2-\|X_*\|^2)^2+
 \int_0^1 (U'-U_X')^2/(1+X^2)\,ds . \tag{2}
$$
Use variables
$$
 \xi=\sqrt h\,z e+h w,\quad w\perp e,\qquad U=U_X+h\psi,
$$
with $w,\psi$ in $H^1_0$ using derivative norm. For bounded $r$, the sublevel $(E-D)/(\pi^2 h^2)\le r$ lies in a ball of radius $C\sqrt r$ in $(z,w,\psi)$ by (2), the spectral gap on $e^\perp$, $\delta/h\ge c$, and the uniform bound on $X$ from $E$. On fixed balls the rescaled energy and all derivatives converge uniformly to
$$
 z^2+4vz^3+z^4 +\pi^{-2}\big(\|w'\|^2-\pi^2\|w\|^2+\|\psi'\|^2\big).
$$
In fact the first quadratic gives $(1-4v^2)z^2$ and the square contributes $(z^2+2vz)^2$. The formulas are smooth in $\sqrt h,v$ after cancellation of these powers, using the one-dimensional Sobolev bound.

For the coordinate integration in (1) put $S=\sqrt{s(1-s)}$ and use coordinates
$$
 \frac{X(s)-X_*(s)}{\sqrt h(e(s)+\sqrt h\,S)},\qquad
 \frac{U(s)-U_{X_*}(s)}{hS} . \tag{3}
$$
The area Jacobian is $h^{3/2}(e(s)+\sqrt h\,S)S/\sqrt{1+X(s)^2}$. These two evaluation functions have bounded derivatives on fixed balls uniformly in $s$. Indeed $|w(s)|\le S\|w'\|$ and likewise for $\psi$. The normalized longitude drift from $U_X-U_{X_*}$ is bounded with its derivatives by the integral formula for $U_X$, since the difference of its derivatives in path time is $O(h)$ and the drift vanishes at both endpoints.

For fixed $0<s<1$, (3) tends to the pair $z,\psi(s)/S+f_s(z)$ for some smooth drift independent of $w,\psi$, by expanding $U_X$. Thus the limiting minimum at pinned coordinates $(z,y)$ is
$$
 z^2+4vz^3+z^4+(y-f_s(z))^2/\pi^2.
$$
The least squared derivative norm at prescribed $\psi(s)$ is $\psi(s)^2/S^2$. To justify passage of the pinned minimum through the limit on bounded sublevels, take weakly convergent subsequences in the above ball. The positive quadratic terms are weakly lower semicontinuous and evaluations are weakly continuous. Conversely a limiting minimizer can be adjusted by $o(1)$ in $z$ and then in the piecewise linear evaluation direction of $\psi$ to attain the exact pin. This proves convergence for the positive part in (1). Its rescaled support and integrand are bounded uniformly in $s$ for bounded $r$. Integrating out $y$ and then $s$ gives fact 1, since the limiting weight is proportional to $e(s)S$.

For fact 2 the derivative of (3) at zero has a uniformly bounded right inverse. In the transverse component the coefficient on $z$ is $e(s)/(e(s)+\sqrt h S)$. If this is below $1/2$, use $w$ instead. The evaluation norm on $e^\perp$ is $\sqrt{S^2-e(s)^2/\pi^2}$ by orthogonal projection in derivative norm, comparable to $S$ in this case. The longitude component can always be corrected using $\psi$ at unit normalized cost. The rescaled energy Hessian at zero is bounded and uniformly positive by (2). Consequently the pinned minimum near zero is smooth with uniformly bounded derivatives and uniformly positive two-dimensional Hessian. Explicitly, the Lagrange multiplier system has linearization with diagonal blocks $H,0$ and off-diagonal blocks $B^*,B$, for energy Hessian $H$ and pin derivative $B$. Its Schur complement $-BH^{-1}B^*$ is uniformly invertible by the right inverse bound. The implicit function theorem applies on a uniform ball since all higher derivatives are bounded. The sublevel bound excludes external minimizers for small $r$. These estimates persist under $v$ and $h\partial_h$ differentiation since the fractions in (3) have bounded such derivatives. They hold for $|v|\le1/\sqrt6+\epsilon$ for small fixed $\epsilon$ because $\delta/h$ stays positive.

In the pin plane the minimum can now be written as $|q|^2$ by taking the positive matrix square root of its Taylor-integral quadratic form as a local coordinate change. The Jacobians and their derivatives are uniformly controlled. Integrate $(r-|q|^2)_+$ against the smooth transformed area weight. Odd terms vanish and Taylor expansion through degree three proves the uniform expansion. Positivity follows already from interior $s$. Coefficient convergence follows from fact 1 and the uniform remainder by extracting the first two coefficients successively. The same estimates hold for the normalized expansion with parameter derivatives.

For fact 3, on a fixed interior $s$ interval choose $\xi=c_1\tau^{1/4}e$ and $U-U_X=c_2\sqrt\tau\,e$ with $c_i$ ranging in a sufficiently small fixed box. If $\tau\ge\pi^2 h^2$, (2) gives energy excess at most $\tau/2$. The image area is at least a constant times $\tau^{3/4}$ by triangularity. Equation (1) gives the desired bound. The same argument with constants depending on a positive lower bound for $r$ handles compact intermediate ranges.

## The second lift

Write $g=D(\pi+a,b)-D(\pi-a,b)$. Then $g\asymp a$ by comparing the angular terms in the two energies on each minimizing path in turn. The longer-lift volume $V_+$ vanishes unless $g\le\tau$. The true diamond is the union of the two projected diamonds. Each projects injectively for small support since their near-minimizing paths stay uniformly close to their respective central segments of angular extent $\pi$. This follows by compactness of bounded length paths at constant speed and uniqueness of the central lifted minimizer.

The overlap is $O(\tau^4)$. Indeed by compactness the projected tubes can intersect only near the endpoints. Near one endpoint let $l$ be spatial distance from it. The two distances to the far endpoint in the specified lifts have opposite longitudinal gradients up to a uniformly small error. All minimizing initial tangents are close to their respective central tangents by compactness and lifted uniqueness at the central pair. Even at a cut this bounds distance increments, by first variation along a short radial segment and integration of the almost everywhere derivative of the Lipschitz distance. Thus the average of the two remaining distances is at least the shorter full distance minus $l/2$ in sufficiently small neighborhoods. A point in both diamonds has $l/2\le T-\sqrt{D}=O(\tau)$, and its allowed time range is $O(\tau)$. This works at both endpoints including the free spatial coordinate. The lower bound from facts 2–3 is at least $c\tau^2$. Hence replacing the union volume by the sum gives a holomorphic error through $\operatorname{Re}p<3/2$ by the integrable bound $C\tau^{2-2\operatorname{Re}p}$ on compact $p$ sets with positive real part.

Consider the difference
$$
 (V_-+V_+)^{-p}-V_-^{-p},\qquad 0\le g\le\tau . \tag{4}
$$
Put $H=|b|^{2/3}$, so $|db|=(3/2)H^{1/2}dH$ on each side in the measure. For $\tau\ge\epsilon H^2$, $a=O(\tau)$ implies $h\le C(a+H)\le C_\epsilon\sqrt\tau$ by the endpoint formulas. Hence $V_-\ge c_\epsilon\tau^{7/4}$. The $a,b$ measure here is $O(\tau^{7/4})$, so (4) is absolutely integrable for $\operatorname{Re}p<11/7$.

For $0<\tau<\epsilon H^2$ use $y=g/\tau\in[0,1]$. Both lifts are regular perturbations of $a=0$ in the rescaled coordinates. To see this put $\delta=H d$, $m=\sqrt H\,k$ in the equations for $a/H$ and $b/H^{3/2}=\pm1$. These are smooth in $H,d,k$ with invertible Jacobian in $d,k$ at $a/H=0$ by the leading Jacobian above. Both signs of $a$ therefore give $h\asymp H$, $|v|$ near $1/\sqrt6$ and $L<\pi$. Formula (2) proves global minimality for these stationary paths. The scaled parameters change by $O(\tau/H)$ relative to zero angular offset. Also $da=\tau(1/g_a)\,dy$ with $g_a$ positive and varying by $O(\tau/H)$ since the longitude derivative of $D$ is $2L$ on each branch. Put $q=\tau/H^2$. Fact 2 yields
$$
 V_-=\tau^2 H^{-1/2}(A_0(H)+O(q)),\qquad
 V_+=\tau^2 H^{-1/2}(1-y)^2(A_0(H)+O(q)),
$$
where $A_0$ is bounded above and below by positive constants. Freeze the smooth test and coordinate weights at $\tau=a=0$ with error $O(q)$. Thus the integrated expression (4) takes the form
$$
 \int dH\, H^{(9-7p)/2}\int_0^\epsilon q^{1-2p}
 \big(C(H,p)+O(q)\big)\,dq .
$$
The coefficients are bounded on compact $p$ sets and holomorphic in $p$, with the same control for the remainder divided by $q$. Subtract the constant term explicitly. The only possible pole below $3/2$ here is $p=1$. In particular this difference stays bounded near $9/7$.

## The single-lift coefficient

For the shorter lift the change of variables gives
$$
 \int dh\,h^{(7/2)(1-p)}\int dv\int_0^\infty
 W(h,v,r) F_{h,v}(r)^{-p}\,dr . \tag{5}
$$
The weight includes the test, regular Jacobians and the allowed $v$ range. For fixed finite $r$ it tends to a positive constant on $|v|<1/\sqrt6$, zero outside the closed interval. It is bounded, compactly cut off in $h$ and $\tau$, with a uniform Taylor expansion through first order in $r$ at zero and remainder $O(r^2)$ by the coordinate formulas. For $0<\operatorname{Re}p<1/2$ the original integral converges from $V_-\ge c\tau^2$.

Continue the inner $r$ integral by subtracting the first two small-$r$ terms $r^{-2p}(c_0+c_1 r)$ on a fixed short interval and adding their elementary continued integrals. Fact 2 gives poles only at $1/2,1$ below $3/2$. In the large-$r$ tail fact 3 gives a uniform integrable bound for $\operatorname{Re}p>4/7$. Across smaller real parts use the finite cutoff $r\le C h^{-2}$, giving at most a factor
$C(1+|\log h|)(1+h^{-2+7\operatorname{Re}p/2})$,
integrable against the $h$ weight there. This proves meromorphic continuation for $0<\operatorname{Re}p<9/7$. Contributions away from $h=0$ stay bounded near $9/7$.

With $p_*=9/7$, multiply (5) by $p_*-p$ and take $p\uparrow p_*$. Since the exponent of $h$ is $-1+(7/2)(p_*-p)$, the limit is a positive constant times
$$
 \int_{-1/\sqrt6}^{1/\sqrt6}
 {\rm FP}\int_0^\infty F_v(r)^{-p_*}\,dr\,dv . \tag{6}
$$
FP denotes the small-$r$ subtraction just described. Indeed after subtraction the inner integral converges by dominated convergence as $(h,p)\to(0,p_*)$ by facts 1–3. The normalized $h$ integral then takes its limiting value at zero. The two angular sides give the same sign.

## A sign certificate for (6)

Let $c=\int_{-1}^1(1-z^2)^{3/2}dz=3\pi/8$, so $F_v(r)=cr^2(1+O(r))$. Write $p=p_*$ temporarily. By convexity,
$$
 F_v^{-p}\ \ge\ (1+p)(cr^2)^{-p}-p(cr^2)^{-p-1} F_v .
$$
The difference is integrable at zero, of order $O(r^{2-2p})$, so this inequality holds for the finite parts as well. At infinity $F_v=O(r^{7/4})$ by quartic growth, and all terms are integrable there. The pure power integrates to zero in the finite-part convention. It suffices that the average over $v$ of
$$
 {\rm FP}\int_0^\infty r^{-2p-2} F_v(r)\,dr
$$
be strictly negative.

Compute this last quantity first for $3/8<p<1/2$ and continue. With $B=2p-1/2$, integrating $r$ first yields
$$
 {\rm B}(B,5/2)\int_{\mathbb R}
 |z|^{-2B}(1+4vz+z^2)^{-B}\,dz .
$$
Expand in $4vz/(1+z^2)$, whose absolute value is at most $2/\sqrt6<1$. Odd terms vanish. The even term of degree $2k$ gives the beta factor
$\operatorname{B}(1/2-B+k,2B-1/2+k)$
times $(B)_{2k}(4v)^{2k}/(2k)!$. Uniformly averaging over $v$ replaces $v^{2k}$ by $6^{-k}/(2k+1)$. Hence the continued average equals
$$
 {\rm B}(B,5/2)\,{\rm B}(1/2-B,2B-1/2)\,
 {}_2F_1(1/2-B,2B-1/2;3/2;2/3).
$$
This continuation agrees with the finite part by the same small-$r$ expansion and integrable tail. At $p_*$, $B=29/14$ and both beta factors are positive since $\Gamma(-11/7)>0$. The hypergeometric factor is strictly negative. Its numerator parameters are $-11/7,51/14$. Terms from degree two on are positive, with consecutive ratio below $3/4$ by clearing denominators. The included exact rational check bounds the sum through degree 24 plus the remaining geometric tail between $-0.411$ and $-0.409$.

Thus (6) is strictly positive. Neither the second lift nor the signed layer polynomial removes the resulting divergence in the Mellin transform. This gives a smooth globally hyperbolic counterexample with compactly supported field and leaves unchanged the local results under the regularity assumptions in the cited work.
