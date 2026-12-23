# A single nondegenerate minimum of the relaxed pull on a catenoid

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

**Theorem.** For every fixed $0\le m<1$ in [PC-90278](https://github.com/OpenRSI-Foundation/physics-commons/issues/2700), the derivative $P_m=E_m'$ of the minimum half energy per radian has exactly one stationary point $a_m$. It lies in $(0,\sqrt3)$. The derivative $P_m'$ is strictly negative below $a_m$ and strictly positive above it, and $P_m''(a_m)>0$.

The main step is a comparison at fixed conformal coordinate. The normalized response of the profile is strictly concave in that coordinate. For radii up to $\sqrt3$ it increases with radius, while the measure testing the sign of the pull derivative shifts towards smaller coordinates. Both effects favor a positive derivative. For larger radii a single explicit comparison measure suffices.

## 1. Profile facts and notation

Suppress $m$ and write $g(u)=f(u)/u$ with $g(0)=1$. Use $V(u)=\int_u^1 f(y)\,dy$. The expansion of $\operatorname{atanh}$ in the question gives

$$
 f(u)=u\Big(1-\sum_{j\ge1} c_j u^{2j}\Big),\qquad
 c_j\ge0,\quad \sum_j c_j=1 .
$$

For $m>0$ the coefficients are $m^{2j}/((2j+1)(\operatorname{atanh}(m)/m-1))$. The quartic case has $c_1=1$. Thus $g$ is strictly decreasing on $(0,1)$, $g\ge1-u^2$, and

$$
 f''(u)<0,\qquad -u f''(u)\ge2(1-f'(u))\qquad (0<u<1).       \tag{1}
$$

Only fixed $m$ is needed in regularity arguments.

Use $s$ for arclength, $r=\sqrt{a^2+s^2}$, $B=s/r^2$, $p=u_s$, and $u$ for the minimizing profile at radius $a$. We use the [profile argument](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a9f23120558bd9f63fdd04ce7b53797bc056f9a4/neckpull/model.md) and [smooth radius response](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a9f23120558bd9f63fdd04ce7b53797bc056f9a4/neckpull/linear.md) of Zhang and Cui. Here are the details relevant to the proof.

* The minimizer is unique, increases strictly from zero to one, and satisfies $p_s=-Bp-f(u)$. Indeed one may take a monotone minimizing sequence by running maxima, use compactness on bounded intervals and recover the end value by finite energy. Interpolating the squared fields gives uniqueness by strict convexity of $V(\sqrt{\cdot})$ and convexity of the gradient term in the squared field and its derivative. The Euler equation follows by even extension at zero and constant extension of the potential beyond one, followed by clipping. Monotonicity and ODE uniqueness give the strict bounds. Since $(p^2/2-V)_s=-Bp^2$, one has

$$
            p\ge\sqrt{2V}\ge(1-u^2)/\sqrt2,\qquad
            u(s)\ge\tanh(s/\sqrt2).
$$

Both $1-u$ and $p$ decay exponentially, the latter by monotonicity of $p$.
* At fixed $s$ write $D=a\partial_a$. The Dirichlet linearization $L=-\partial_s^2-B\partial_s-f'(u)$ has positive inverse in the order sense. The quadratic form equals

$$
 \int_0^\infty r u^2((z/u)_s)^2\,ds+
 \int_0^\infty r(g(u)-f'(u))z^2\,ds
$$

on interior tests. The second term controls the tail and every compact subinterval away from zero. A normalized sequence with form tending to zero would have bounded weighted derivative norm since $f'$ is bounded. Its mass near zero is uniformly small by the Dirichlet trace, so the form has a positive spectral gap. Testing negative parts gives the order assertion. The equation controls the weighted second derivative. Consequently the implicit function theorem in weighted Dirichlet $H^2$ with target weighted $L^2$ gives smooth dependence, using the fixed base weight $r$ locally in $a$. The nonlinear map is smooth there since the profile range stays inside an interval of analyticity and $H^2$ embeds in $C^1_b$. The local solution stays positive by its initial derivative and uniform closeness, tends to one, and cannot exceed one by the equation. Positive solutions with these ends are unique by differentiating $r(u_1'u_2-u_2'u_1)$ and using strict decrease of $g$ on any interval where $u_1>u_2$ starting from unequal initial slopes.
* Differentiating the equation and testing $sp$ gives

$$
 L(-Du)=2a^2sp/r^4,\qquad L(sp)=2a^2sp/r^4+2f(u).
$$

Hence $0\le-Du\le sp$. The first variation gives

$$
 P=\int_0^\infty \frac a r (p^2/2+V(u))\,ds
   =2a\int_0^\infty \cosh^2 t\,V(v(t))\,dt,                    \tag{2}
$$

where $s=a\sinh t$ and $v(t)=u(a\sinh t)$. The second expression comes from varying $a$ at fixed conformal profile. Smooth dependence also gives smoothness of the minimum energy. The exponential bounds above, uniform locally in $a$ by monotonicity and $u\ge\tanh(s/\sqrt2)$, justify the first derivatives of (2) used below.

## 2. A response equation and a sign formula

From now on $D=a\partial_a$ acts at fixed $t$, and primes on functions of $t$ mean $t$ derivatives. Put

$$
 x=\tanh t,\qquad w=(v')^2,\qquad
 l=-v''/v',\qquad \kappa=2l,\qquad h=\frac{Dv}{v'}.
$$

Thus $v'=rp>0$, $v''=-a^2\cosh^2t\,f(v)$, $w'=-\kappa w$ and $0\le h\le x$ by the arclength response bound and $Dv=Du+sp$ with $Du$ taken at fixed $s$. Differentiating the equation for $v$ gives

$$
 \mathcal L_\kappa h:=-h''+\kappa h'+\kappa xh=\kappa,\qquad h(0)=0. \tag{3}
$$

Indeed $(Dv)''=2v''-a^2\cosh^2t\,f'(v)Dv$ and $v'''=2xv''-a^2\cosh^2t\,f'(v)v'$. The divergence form is

$$
             -(w h')'=(-w')(1-xh).
$$

The right side is integrable, so $wh'$ has a limit at infinity. A nonzero limit contradicts boundedness of $h$ since $w\to0$. Therefore

$$
                h'(t)=\frac{\int_t^\infty(-w')(1-xh)\,d\tau}{w(t)}. \tag{4}
$$

All functions under integrals are evaluated at the integration variable. Since $0\le h\le x<1$ at finite $t$, this gives $h'>0$. Consequently $1-xh$ is strictly decreasing and (4) is strictly less than $1-x(t)h(t)$. In particular

$$
             0<h'<1,\qquad h''=-\kappa(1-xh-h')<0\quad(t>0). \tag{5}
$$

The sign formula is

$$
                 a^2P'(a)=\int_0^\infty w x x'(2h-t)\,dt.    \tag{6}
$$

To verify it, let $W(t)=\int_0^t\cosh^2 y\,dy$, $G=W/W'=(x+t x')/2$, and $d\mu=-w'\,dt=2a^2\cosh^2 t\, f(v)v'\,dt$. Differentiate the second expression in (2), and integrate its potential term by parts using $W$. This gives $a^2P'=\int(G-h)\,d\mu$. Since $G'-x'=-t x x'$, one has $\int(G-x)\,d\mu=-\int w t x x'\,dt$. Testing (3) against $x$ in divergence form gives

$$
 \int(x-h)\,d\mu=\int w h'x'\,dt-\int h x'\,d\mu
                =-\int w h x''\,dt=2\int w h x x'\,dt.
$$

This proves (6). All boundary terms vanish by $x(0)=h(0)=G(0)=0$, boundedness of $h,h'$ and the profile tails.

We will use the following comparison. If a bounded smooth $z$ satisfies $z(0)=0$, has bounded first derivative and $\mathcal L_\kappa z\ge0$, then $z\ge0$. Multiply by $w$ and test with the negative part. The boundary term at infinity vanishes and both $\int w|(z_-)'|^2$ and $\int(-w')x z_-^2$ must vanish. This applies to the differences used below.

## 3. Monotonicity of the logarithmic slope for $a\le\sqrt3$

First record an estimate valid for every radius. Using the mechanical energy identity, monotonicity of $p$ and $B\le1/(2a)$ gives

$$
 p^2=2V(u)+2\int_s^\infty Bp^2\,ds
 \le g(u)(1-u^2)+p(1-u)/a
 \le g(u)^2+p g(u)/a .
$$

Thus

$$
 \frac{p}{g(u)}\le C_a:=\frac{a^{-1}+\sqrt{a^{-2}+4}}2,\qquad
 l=\frac{r f(u)}p\ge\frac{ru}{C_a}\longrightarrow\infty.         \tag{7}
$$

**Lemma.** For $0<a\le\sqrt3$ one has $l'(t)>0$ for $t\ge0$.

Write $A=a^2\cosh^2 t$. Differentiation gives

$$
             l'=2xl+l^2+A f'(v),\qquad l'(0)=a^2.
$$

At a zero of $l'$ in $t>0$, necessarily $f'(v)<0$. A second differentiation and elimination of $Af'(v)$ give

$$
 \frac{l''}{l}
   =2(1-3x^2-xl)+(2x+l)\frac{f''(v)}{-f'(v)}v'
   <2(1-3x^2-xl)-2(2x+l)\frac{v'}{v},                         \tag{8}
$$

by (1). This is negative for $x^2\ge1/3$.

For $0<x^2<1/3$ we claim

$$
                    2x\frac{v'}{v}>1-3x^2 .                   \tag{9}
$$

In fact $v-tv'=\int_0^t y a^2\cosh^2 y\,f(v(y))\,dy$, and $f(v(y))\le v(t)$. By convexity, $\sinh y\le (y/t)\sinh t$ on this interval. Hence

$$
 t\frac{v'}{v}\ge1-a^2t^2(1/2+\sinh^2 t/4)
 \ge1-\frac{15}{8}t^2
 \ge1-\frac{245}{96}x^2.
$$

Here $\sinh^2 t\le1/2$ and the series of $\operatorname{atanh}$ gives

$$
 t/x\le1+\frac{x^2}{3(1-x^2)}\le1+x^2/2\le7/6 .
$$

On the other hand $t(1-3x^2)/(2x)\le1/2-5x^2/4$. The lower bound on $tv'/v$ exceeds this last expression by at least $1/2-(125/96)x^2>0$, proving (9).

Thus (8) is strictly negative at every zero of $l'$. Each such zero would be a strict downward crossing. There could then be no return to increasing values of $l$, contradicting (7). This proves the lemma.

## 4. Each stationary point below $\sqrt3$ is an upward simple crossing

Differentiating $w=(v')^2$ and $\kappa=-(\log w)'$ yields

$$
          D\log w=2h'-\kappa h,\qquad
          D\kappa=-2h''+\kappa'h+\kappa h'>0                  \tag{10}
$$

for $0<a\le\sqrt3$ and $t>0$, by (5) and §3. The first expression in (10) is therefore strictly decreasing in $t$.

For $0<a_1<a_2\le\sqrt3$ use subscripts for the corresponding profiles. Equation (3) gives

$$
 \mathcal L_{\kappa_2}(h_2-h_1)
       =(\kappa_2-\kappa_1)(1-h_1'-x h_1)\ge0 .
$$

The comparison at the end of §2 gives $h_2\ge h_1$. Also $w_2/w_1$ is strictly decreasing in $t$, by integrating (10) in $\log a$.

Let $a_0<\sqrt3$ be a zero of $P'$ and use subscript $0$ there. By strict concavity and $h_0(0)=0$, the function $h_0(t)/t$ decreases strictly to zero. Thus $F_0=2h_0-t$ has exactly one positive zero $T$ and goes from positive to negative, since its weighted integral vanishes by (6).

For $a_0<a\le\sqrt3$ let $b(t)=w_a(t)/w_0(t)$, with the subscript $a$ denoting the chosen radius. We have

$$
 a^2P'(a)\ge\int_0^\infty w_0 x x' F_0(t)\,[b(t)-b(T)]\,dt.    \tag{11}
$$

Indeed, decrease $h_a$ to $h_0$ in (6) and subtract the zero integral multiplied by $b(T)$. The integrand on the right is nonnegative at every $t$.

For strict nondegeneracy, retain just a fixed nonempty closed interval $J$ of positive length inside $(0,T)$. Divide (11) by $\log(a/a_0)$ and let $a\downarrow a_0$. Only compact-interval differentiation is needed on the right. With $B_0(t)=(D\log w)(a_0,t)$, this gives

$$
 a_0^3P''(a_0)\ge
    \int_J w_0 x x' F_0(t)[B_0(t)-B_0(T)]\,dt>0
$$

by (10). In particular every zero in this range is a strict upward crossing.

## 5. A comparison at every larger radius

Assume $a\ge\sqrt3$. Then $C_a\le4/3$ by its quadratic equation. The bound $\tanh z\ge z/\sqrt{1+z^2}$ for $z\ge0$ follows from $\sinh z\ge z$. Together with (7) and §1 it gives

$$
 \frac{l}{x}\ge\frac{(a^2+s^2)u}{s C_a}
 \ge\frac{3(3+s^2)}{4\sqrt{2+s^2}}
 \ge\frac{9}{4\sqrt2}>\frac32 .
$$

The penultimate inequality follows by differentiating in $s^2$. Hence $\kappa>3x$ on $t>0$.

Since $\mathcal L_\kappa x=\kappa+2xx'\le5\kappa/3$, comparison gives $h\ge3x/5$. Moreover $w/\operatorname{sech}^3 t$ decreases strictly, by its logarithmic derivative $-\kappa+3x$. The function $F_*(t)=6x/5-t$ changes sign exactly once from positive to negative on $t>0$, and

$$
                     \int_0^\infty\operatorname{sech}^3 t\,x x' F_*(t)\,dt=0 .
$$

To check the last equality put $I=\int_0^\infty\operatorname{sech}^5t\,dt$. Integrating the derivative of $x\operatorname{sech}^5t$ gives $\int x^2\operatorname{sech}^5t\,dt=I/6$, and integrating by parts gives $\int t x\operatorname{sech}^5t\,dt=I/5$.

Subtract the value of $w/\operatorname{sech}^3t$ at the sign change, exactly as in (11). Strict decrease gives

$$
               a^2P'(a)\ge\int_0^\infty w x x' F_*(t)\,dt>0 .
$$

## 6. Existence and conclusion

For completeness, only divergence of the pull at the other end is needed. Put $J_0=v'(0)$ and $\ell=\operatorname{asinh}(1/a)$. Concavity of $v$ gives

$$
 J_0\ell\ge v(\ell)=u(1)\ge\tanh(1/\sqrt2)>0.
$$

On $0\le t\le1$, $v'(t)\ge J_0-a^2\cosh^2(1)\ge J_0/2$ for sufficiently small $a$, since $f\le1$ and $a^2\ell\to0$. Keeping the kinetic term in the first expression of (2) gives

$$
 P(a)\ge\frac1{2a}\int_0^1 w\,\operatorname{sech}^2t\,dt
      \ge \frac{J_0^2\tanh(1)}{8a}\longrightarrow\infty .
$$

Thus $P'$ is negative somewhere below $\sqrt3$, and §5 makes it positive at $\sqrt3$. There is a zero in between. By (11) there is no later zero up to $\sqrt3$, and §5 excludes all higher ones. Applying the same comparison to a hypothetical earlier zero rules it out. Continuity gives the two strict derivative signs and §4 gives nondegeneracy. This proves the theorem.
