# PC-91125 · The sharp exponential residual rate for unrestricted positive plasma mixtures

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[How uncertain is plasma pressure one logarithmic distance beyond a temperature-ratio measurement?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091125/)

**Partial result**

For every limiting pressure profile allowed by the original ratio observations, I prove $\limsup_{s\downarrow0}s\log|A(s)-\Gamma(5/2)Q(s)^{5/2}|\le-2/K(1/2)$, where $Q$ and $A$ are the zeroth and $3/2$ Laplace moments of the limiting rescaled measure. The constant $2/K(1/2)\simeq1.18641529$ is optimal. This raises the earlier general bound $2/\pi$ to the rate previously obtained under an exponential envelope. The proof permits arbitrary positive measures, including atoms and tails without an exponential moment.

This is a partial result. A sharp necessary exponent and examples attaining it do not characterize all feasible limiting profiles. The existence and value of the unrestricted worst pressure discrepancy limit are still open.

## 1. Result and starting facts

Let $p=5/2$, $L=\log(1/\epsilon)$ and let $\nu_L$ be the image of $L\mu_L$ under $x=L\beta$ for an arbitrary feasible family or sequence. Pass to any vaguely convergent subsequence with limit $\nu$ and put
$$
 Q(s)=\int e^{-sx}\,d\nu,\qquad A(s)=\int x^{3/2}e^{-sx}\,d\nu,\qquad
 D(s)=A(s)-\Gamma(p)Q(s)^p .
$$

**Theorem.** Without any density, variation or tail assumption beyond those in PC-91125,
$$
 \limsup_{s\downarrow0}s\log|D(s)|\le-\kappa_*,
 \qquad
 \kappa_*=\left(\int_2^\infty
      \frac{du}{\sqrt{(u^2-1)(u^2-4)}}\right)^{-1}
      =\frac{2}{K(1/2)} .
$$
Here $K$ uses the elliptic modulus. The constant is best possible. This settles the sharp necessary residual exponent. Determining the extremal pressure at $s=1$ still requires additional information.

Use the following results of [Zhang and Cui, §§4–9](https://github.com/DelicateNorman/filtration-horizon/blob/b47449ee5957edd682681c918ec4ab062e681310/proof.md) and [Soga, §§1–3](https://github.com/gawakkyu0603-bit/physics/blob/41924ca113673c8c9360bcd3b08b7145feafc30a/OpenRSI-Physics/physics-commons-pc91125/solution.md). The original measures converge weakly to $e^{-\beta}d\beta$ by fixed-argument pressure recovery, $M_{5/2}(0)$ is uniformly bounded, and
$$
 F(y)=P(y)M_{5/2}(y)-pM_1(y)M_{3/2}(y)
$$
is uniformly bounded on the right half-plane and bounded by $C e^{-L}$ on $[0,1]$. The scaled measures are vaguely precompact, their moments converge locally in the open right half-plane, $sQ(s)\to1$ and $A(s)/Q(s)^p\to\Gamma(p)$ as $s\downarrow0$. Also $L P(Ls)\le C/s$ for $0<s\le1$. Soga gets exponent $2/\pi$ generally and $\kappa_*$ with an envelope approaching rate one. We establish the latter using positive tests of the observed residual.

Throughout let $\sigma$ be the signed measure representing $F$, the image under $(x,y)\mapsto x+y$ of $J(x,y)d\mu_L(x)d\mu_L(y)$, where
$$
 J(x,y)=\tfrac12[x^p+y^p-p(x^{3/2}y+y^{3/2}x)].
$$
It has uniformly bounded total variation. The letters $x,y$ in this representation are original inverse temperatures. Constants may depend on the fixed parameters chosen below.

## 2. An initial exponential estimate on a linear interval

For every $0<a<1$ there exist $\eta>0$ and $C$ such that
$$
       \int_{x\le\eta L}(1+x^p)e^{ax}\,d\mu_L(x)\le C. \tag{1}
$$
Fix $a<a'<1$. Take $N=\lfloor cL\rfloor$ with $c>0$ small, and for $0\le h\le a'$ put $w_h(x)=(1+h(1-e^{-x/N}))^N$. This is increasing in $x$ and $w_h(x+y)\le w_h(x)w_h(y)$ by expansion of the two factors. The sum of absolute coefficients in $e^{-x/N}$ is $(1+2h)^N$, so $|\int w_h\,d\sigma|\le C e^{-L}(1+2a')^N=o(1)$ uniformly.

Write $U=\int x^p w_h\,d\mu_L$. By monotonicity for the positive part of the formula and submultiplicativity for the subtracted part,
$$
 U\le o(1)+p\left(\int x^{3/2}w_h\,d\mu_L\right)
               \left(\int x w_h\,d\mu_L\right).
$$
For either integral the part up to fixed $T>1$ is bounded by an absolute-in-$T$ constant $C_{a'}$ for all sufficiently large $L$ depending on $T$. Indeed $w_h\le e^{a'x}$ and weak convergence gives the bound by the corresponding finite reference integral plus one. The remaining parts are at most $U/T$ and $U/T^{3/2}$. Choose a fixed barrier larger than the initial $U$ at $h=0$ and $2p(C_{a'}+1)^2$, then $T$ so large that equality at that barrier contradicts the estimate. Continuity in $h$ bounds $U$ up to $a'$. On $0\le x\le\eta L$ the weight $w_{a'}$ dominates $e^{ax}$ for small fixed $\eta$ by its log slope at zero and scaling by $N$. This proves (1).

## 3. A family of positive tests

Fix $a$ as above. Put $k_a=(\int_{a+1}^\infty [(u^2-a^2)(u^2-(a+1)^2)]^{-1/2}du)^{-1}$. Use the slit measure
$$
 d\rho(v)=\frac{k_a\,dv}{\pi\sqrt{(v^2-a^2)((a+1)^2-v^2)}}\quad(a<v<a+1).
$$
Its logarithmic potential with kernel $\log|(w+v)/(w-v)|$ equals one on the slit, and $2\int v\,d\rho=k_a$. These follow by the substitution $v^2=u$ in the derivative of the potential, as in [Soga's recovery proof, §3](https://github.com/gawakkyu0603-bit/physics/blob/41924ca113673c8c9360bcd3b08b7145feafc30a/OpenRSI-Physics/physics-commons-pc91125/recovery.md). Use a fixed $0<\delta<1/4$ and let
$$
       \zeta=(1-\delta)\rho|_{[a+\delta,a+1-\delta]} .
$$
Take $n=\lfloor L\|\zeta\|/2\rfloor$ equal-mass mid-quantiles $v_i$ of this measure. Thus $(2/L)\sum\delta_{v_i}\to\zeta$, with spacings comparable to $1/L$. Uniformly in $i$,
$$
 \frac2L\sum_{j\ne i}\log\frac{v_i+v_j}{|v_i-v_j|}
                  \le 1-\delta+o(1). \tag{2}
$$
Indeed the continuous truncated log kernel has uniformly converging quadrature. The omitted part within distance $r$ is $O(r(1+|\log r|)+L^{-1}\log L)$ by the spacing bound and summing $\log(CL/j)$, and the analogous integral bound holds by bounded density.

Set $\lambda_i=(v_i-a)/2$. In the span of $e^{-\lambda_i x}$ on $x\ge0$ use the norm with weight $e^{-h x}dx$ for $0\le h\le a$. Let $K_h(x)$ be the sum of squared basis values for a real orthonormal basis. Define
$$
                       W_h(t)=1+\int_0^t K_h(x)\,dx.
$$
These increasing positive functions can be tested using the original observation interval. To see the coefficient cost, put $s_i=\lambda_i+h/2$, $B_h(z)=\prod_i(z-s_i)/(z+s_i)$, and $r_i=\operatorname{Res}_{z=-s_i} B_h(z)$. With $G_{ij}=1/(s_i+s_j)$, the Gram matrix, we have
$$
 (G^{-1})_{ij}=\frac{r_i r_j}{s_i+s_j},\qquad
 K_h(x)=e^{hx}\int_x^\infty b_h(t)^2\,dt,\qquad
 b_h(t)=\sum_i r_i e^{-s_i t}. \tag{3}
$$
The inverse follows by evaluating $B_h(z)=1+\sum r_i/(z+s_i)$ and its derivative at $s_j$ (use $r_j B_h'(s_j)=-1$). Expanding the integral then gives the second identity. The residue product
$|r_i|=2s_i\prod_{j\ne i}(s_i+s_j)/|s_i-s_j|$ is largest at $h=a$. By (2), $\max_i |r_i|\le\exp((1-\delta+o(1))L/2)$. The tests $W_h$ are linear combinations of $1$ and $e^{-(\lambda_i+\lambda_j)t}$ with rates in $[\delta,1-\delta]$ for the latter. Their total absolute coefficient sum is at most $\exp((1-\delta+o(1))L)$. Consequently
$$
                   \sup_{0\le h\le a}\left|\int W_h\,d\sigma\right|=o(1). \tag{4}
$$

We need three additional bounds. First $K_h(0)=2\sum s_i=O(L)$ by the inverse formula and the expansion of $B_h$ at infinity, so $W_h(t)\le C L e^{at}$ for large $L$. Second $W_0\le1+n$ by orthonormality. Third,
$$
                W_h(t+r)\le C L W_h(t)W_h(r). \tag{5}
$$
Indeed translation $T_t f(x)=f(x+t)$ preserves the span, with squared operator norm at most $e^{ht}$. Its squared Hilbert–Schmidt norm is $\int_0^\infty e^{-hr} K_h(t+r)dr$. By (3), $e^{-hr}K_h(t+r)\le K_h(t)$. For $r>C_0L$ the integral is bounded by one for large enough $C_0$, since the basis kernel has the exponential coefficient bound above and $\lambda_i+\lambda_j\ge\delta$. For $t\ge1$, $K_h(t)\le C W_h(t)$ by integrating (3) over $[t-1,t]$. Thus $\|T_t\|^2\le CL W_h(t)$ for $t\ge1$, also for smaller $t$ by the direct norm bound. Apply the evaluation functional to $T_t$ to get $K_h(t+r)\le\|T_t\|^2 K_h(r)$ and integrate to obtain (5).

## 4. Uniform control of the positive tests

The key bound is
$$
                U_h=\int x^p W_h(x)\,d\mu_L(x)\le C L . \tag{6}
$$
Here the sign of the original nonlinear residual matters. Put $T=\eta L$ from (1). If $x\ge16y$, then $J(x,y)\ge x^p/4$ by substitution. In the integral (4) the region $x>T$, $y\le2$ thus contributes at least $\tfrac18\int_{x>T} x^p W_h(x)\,d\mu_L(x)$ by the unit mean. The region $\max(x,y)\le T$ has absolute contribution $O(L)$ by (1), since $W_h(x+y)\le CL e^{a(x+y)}$. This also controls the part of $U_h$ up to $T$. All remaining negative contributions require $x,y>T/16$ and comparability within a factor of 16. There $|J(x,y)|\le C(xy)^p/T^p$. By (5) we conclude
$$
                     U_h\le C_1 L+C_2 L^{1-p} U_h^2 .
$$
At $h=0$ we have $U_0=O(L)$ by $W_0\le1+n$. Choose a fixed $C_3$ larger than $2C_1$ and the initial bound coefficient. Equality $U_h=C_3L$ contradicts the inequality for large $L$ since $p>2$. Continuity proves (6). The same sign split, or the fact that the integral of $W_h$ against the negative part of the kernel is now $O(L)$ and (4) holds, yields
$$
                   \int W_h(t)\,d|\sigma|(t)\le C L. \tag{7}
$$

## 5. Matching the growth of the test to the interpolation error

Only $h=a$ is needed henceforth. Write $B=B_a$, $b=b_a$, $W=W_a$. Define
$$
 H(r)=\int\log\frac{v+2r}{v-2r}\,d\zeta(v),\qquad
 g(u)=\min_{0\le r\le a/2}\{(a-2r)u+H(r)\}.
$$
For $u$ in any fixed compact subset of $[0,\infty)$ we claim uniformly
$$
                     \log W(Lu)\ge Lg(u)-o(L). \tag{8}
$$
For $0<r<\min\operatorname{supp}(\zeta)/2$, Plancherel gives
$$
 Z_L(r)=\int_0^\infty e^{2rt} b(t)^2\,dt
       =\frac1{2\pi}\int_{\mathbb R}|B(-r+i\xi)-1|^2\,d\xi,\qquad
          L^{-1}\log Z_L(r)\longrightarrow H(r). \tag{9}
$$
In fact $|B(-r+i\xi)|$ is maximal at zero with log divided by $L$ tending to $H(r)/2$. On any sufficiently small fixed interval around zero the lower estimate for this log differs by arbitrarily little by uniform convergence, and $H(r)>0$. For the upper bound, telescoping the product yields
$|B(-r+i\xi)-1|\le C L |B(-r)|/(1+|\xi|)$, since every factor has modulus at least one and at most its value in modulus at zero.

Under the probability density $e^{2rt}b(t)^2/Z_L(r)$, $t/L$ concentrates at $v_r=H'(r)/2$. For either tail outside a fixed neighborhood apply Markov's inequality with the moment ratio $Z_L(r\pm h)/Z_L(r)$, using (9) and small fixed $h>0$. Inserting (3) into $W$ gives
$$
 W(Lu)=1+\int_0^\infty \frac{e^{a\min(t,Lu)}-1}{a}\,b(t)^2\,dt .
$$
For $u>0$ concentration therefore gives a lower exponential rate of at least $H(r)-2r v_r+a\min(v_r,u)$. If the minimizer in $g$ is interior choose $v_r=u$. For a minimizer at zero take $r\downarrow0$ and use $u\le H'(0)/2$. For a minimizer at $a/2$ take $r=a/2$ and use $u\ge H'(a/2)/2$. These cases follow from convexity of $H$. The result at $u=0$ is immediate, and monotonicity of $W$ with continuity of $g$ upgrades the lower bound to the uniform one by a finite grid. This proves (8).

## 6. Continuation at fixed complex observation points

For $\Re z>0$, off $[\delta,1-\delta]$, put
$$
   V(a+z)=\int\log\left|\frac{a+z+v}{a+z-v}\right|\,d\zeta(v).
$$
We show, locally uniformly in this domain,
$$
                     |F(z)|\le\exp[-L V(a+z)+o(L)]. \tag{10}
$$
Consider the inverse Laplace transform $r_z(t)$ of
$$
                    \frac{B(s/2)^2}{s+a+z}.
$$
For $0\le r\le a/2$ shift the inversion line to $\Re s=-2r$. The contribution of $1/(s+a+z)$ is $e^{-(a+z)t}$. For the remaining absolutely convergent integral, telescoping as in (9) bounds $|B(s/2)^2-1|$ by $C L |B(-r)|^2/(1+|\Im s|)$. There are no crossed poles. The denominator has real part at least $\Re z>0$ on the line. Hence
$$
        e^{at}|r_z(t)|\le C_z(1+L)e^{(a-2r)t}|B(-r)|^2 .
$$
As $2\log|B(-r)|/L\to H(r)$ uniformly for $0\le r\le a/2$, minimizing and using (8) bounds the left side by $e^{o(L)} W(t)$ for $0\le t\le C_4 L$. This extends to all $t$ for sufficiently large fixed $C_4$ on each compact $z$ set. Indeed partial fractions give
$$
 e^{at}r_z(t)=B((a+z)/2)^{-2} e^{-zt}
                    +\sum_i(c_i+d_i t)e^{-(v_i-a)t}. \tag{11}
$$
The reflected residue at $-a-z$ gives the first coefficient since $B(-s)=1/B(s)$. The others obey $\sum_i(|c_i|+|d_i|)\le e^{(1-\delta+o(1))L}$ by (2). In detail $B(s/2)=1+\sum_i 2r_i/(s+v_i)$, and its regular part at any pole is at most $1+C L\sum_i |r_i|$ by spacing. Squaring and dividing by the last factor costs at most two powers of the residue bound and polynomial factors since the pole sets stay separated on compact $z$ sets. The first coefficient has modulus at most $\exp(O(L))$. Exponential decay for $t>C_4L$ now suffices as $W\ge1$.

Integrate (11) against $\sigma$. By (7) the left side has absolute integral at most $e^{o(L)}$. At all $u\in[\delta,1-\delta]$ both $F(u)$ and $F'(u)$ are bounded by $e^{-L+o(L)}$. For the derivative, interpolate by a Taylor polynomial about $u$ on a real interval of fixed radius smaller than $\delta/4$. The uniform right-half-plane bound gives a remainder $O(2^{-m})$ there at degree $m$, by using a circle of twice the radius. Take $m=\lceil 2L\rceil$ and apply the Markov polynomial derivative inequality at the center, where the Taylor derivative is exact. Thus the sum in (11) contributes exponentially little. Finally $L^{-1}\log|B((a+z)/2)|^2\to -V(a+z)$, giving (10).

## 7. Transfer to the logarithmic scale

This step avoids losing any polynomial factor at the moving prediction point. For $\Re w>1$ use Soga's normalized function
$$
                 G_L(w)=\frac{L^{9/2} F(L/w)}{(1+w)^9}.
$$
It has a common bound $C$ there up to the boundary. Indeed $\Re(1/w)\ge |w|^{-2}$, and the scaled Laplace moment of order $j$ at $1/w$ is bounded by $C_j |w|^{2(j+1)}$ by taking half the real exponential out and using the zeroth moment bound in §1. The two orders in each product sum to $5/2$.

Fix $A_0>2$, take the half-disk $\Re w>1$, $|w-1|<L/A_0$, and evaluate $\log(|G_L|/C)\le0$ at $w=1+d$ for fixed $d>0$. On the semicircle $w=1+(L/A_0)e^{i\theta}$, $|\theta|<\pi/2$, (10) gives an upper limit for $L^{-1}\log(|G_L|/C)$ of $-V(a+A_0e^{-i\theta})$. The harmonic measure density there is the difference of unit-disk Poisson kernels for points $\pm d A_0/L$ by odd reflection across the diameter. It equals $2d A_0\cos\theta/(\pi L)+O(L^{-2})$. The diameter contributes at most zero. The subharmonic estimate and reverse Fatou for nonpositive integrands yield
$$
 \limsup_L\log(|G_L(1+d)|/C)
 \le-\frac{2d A_0}{\pi}\int_{-\pi/2}^{\pi/2}
               V(a+A_0 e^{-i\theta})\cos\theta\,d\theta .
$$
Use $V(a+A_0e^{-i\theta})=2A_0^{-1}\cos\theta\int v\,d\zeta+O(A_0^{-2})$. Taking $A_0\to\infty$ gives $-2d\int v\,d\zeta$. Next take $\delta\downarrow0$ and $a\uparrow1$. The bound $C$ on $G_L$ is independent of these auxiliary parameters, so the upper bound is $-\kappa_* d$.

The scaled residual converges at $s=1/(1+d)$ to $\mathcal F(s)=Q(s)(-A'(s))-p(-Q'(s))A(s)$. We have proved
$$
 |\mathcal F(s)|\le C(1+1/s)^9\exp[-\kappa_*(1/s-1)],\qquad 0<s<1 .
$$
As $(A/Q^p)'=-\mathcal F/Q^{p+1}$, integration from zero using §1 proves the theorem's upper estimate.

## 8. Sharpness for the residual

The matching example uses the small-variation inverse and recovery already established by Zhang–Cui and Soga. To spell out the input, take
$$
 H_0(x)=c\sum_{j\ge0}\frac{(-\kappa_* x)^j}{j!\,\Gamma(p+j)}
$$
for small nonzero real $c$. This is $c(\kappa_* x)^{-3/4}J_{3/2}(2\sqrt{\kappa_*x})$, tending to zero with integrable derivative by the elementary half-integer Bessel formula. Choose $m_0$ near one solving $m_0-m_0^p=H_0(0)$. The local inverse in [Soga, recovery §2](https://github.com/gawakkyu0603-bit/physics/blob/41924ca113673c8c9360bcd3b08b7145feafc30a/OpenRSI-Physics/physics-commons-pc91125/recovery.md) gives a positive density close to one with small variation and forcing $H_0$. Indeed its inverse acts on $H_0'$ with $m_0$ fixed near one, the value at zero supplies the additive constant, and the vanishing limit of $H_0$ gives limiting density one. Its residual is exactly the Laplace transform of $x^{3/2}H_0(x)$, namely $c s^{-p}e^{-\kappa_*/s}$ by termwise integration. Soga's endpoint recovery theorem for sufficiently small variation makes this a feasible limiting profile. Thus the universal exponent cannot be increased. This use of the restricted inverse is only for sharpness of the exponent, without a recovery claim for general measures.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091125/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9764)

[Zhang and Cui, §§4–9 and 12](https://github.com/DelicateNorman/filtration-horizon/blob/b47449ee5957edd682681c918ec4ab062e681310/proof.md) for the moment controls, sublogarithmic recovery and local inverse. [Soga, #10532](https://github.com/gawakkyu0603-bit/physics/blob/41924ca113673c8c9360bcd3b08b7145feafc30a/OpenRSI-Physics/physics-commons-pc91125/solution.md) for the general rate $2/\pi$, the stronger conditional rate and recovery for small variation, and [his companion argument](https://github.com/gawakkyu0603-bit/physics/blob/41924ca113673c8c9360bcd3b08b7145feafc30a/OpenRSI-Physics/physics-commons-pc91125/recovery.md) for the slit potential, inverse and model forcings. [Brown and Grabovsky](https://arxiv.org/abs/2401.15178) study extrapolation with direct completely monotone data.

## Previous submissions

[Soga #10532](https://github.com/OpenRSI-Foundation/physics-commons/issues/10532) obtained the rate $2/\pi$ in general and $2/K(1/2)$ under an additional envelope condition. This proves the latter for the unrestricted class and uses the previous small-variation recovery to show sharpness.
