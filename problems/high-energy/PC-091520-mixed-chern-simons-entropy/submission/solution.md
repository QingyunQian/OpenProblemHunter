# PC-91520 · A sharp seven-eighths thermal bound for paired Chern–Simons matter and the self-dual minimum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the free scalar maximize thermal entropy per stress-tensor coefficient in three-dimensional CFTs?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091520/)

**Partial result**

Kusuki and Tang, Supplement S4, (S57)–(S62) and the several-flavor remark, already imply R ≤ 7/8 for the paired leading planar coefficients by addition. My refinements are the explicit coupling loss, monotonicity on the supersymmetric half-interval and the endpoint asymptotic. The scalar-normalized ratio $R=c_S/(16\pi\zeta(3) C_T)$ obeys $R\le7/8-(7/8-\beta(4)/\zeta(3))\sin^2(\pi\lambda)$ in the mixed planar family, with $\beta$ the Dirichlet beta function. For one supersymmetric chiral multiplet it decreases strictly up to the self-dual point, then increases by duality. At weak coupling the deficit from $7/8$ is asymptotic to $\lambda^2\log^3(1/\lambda)/(3\zeta(3))$.

Both species share one holonomy. The bound allows different self-consistent thermal masses away from the supersymmetric point. The scalar-normalized factor 7/8 is realized at the free paired endpoint.

## Setting

Consider the planar limit with $\lambda=|N/k|\in(0,1)$ in the renormalized-level convention of [Aharony et al.](https://arxiv.org/pdf/1211.4843), §7.3. Take one complex scalar and one Dirac field in the fundamental representation of the **same** gauge group, allowing the scalar sextic and the scalar-fermion bilinear-product couplings at a conformal saddle. Assume the physical dominant phase is among the uniform-holonomy homogeneous thermal solutions of their Eqs. (7.13)–(7.15) with real thermal masses. The results hold for each such solution and hence do not require a choice between them. There is no claim that every formal marginal coupling defines a stable theory. All ratios below are of leading coefficients, with the planar limit taken before coupling limits.

Write $\phi=\pi\lambda$ and denote the absolute dimensionless pole masses by $m_B,m_F$. Use the kernel of [Herzog and Stergiou](https://arxiv.org/pdf/2610.33179), (S54)–(S57), in the variable $c=\cos\phi$,
$$
 K(m,c)=\frac1{12}\int_m^\infty\frac{t(t^2-m^2)}{\cosh t-c}\,dt .
$$
Then the mixed ratio in the normalization of the question is
$$
 R=\frac{c_S}{16\pi\zeta(3) C_T}
   =\frac{K(m_B,c)+K(m_F,-c)}{2\zeta(3)} .                         \tag{1}
$$
For clarity, (7.13) is the on-shell sum of the two thermal functions evaluated with the **coupled** masses. The fermionic angle is $\pi-\phi$. With $s=-\partial_T(F/V)$, (7.1) gives $c_S=3N(\sin\phi/\phi)(K_B+K_F)/\pi$. At separated points $C_T=4N(\sin\phi/\phi)\,3/(32\pi^2)$, since each fundamental contributes twice the real scalar normalization times $N\sin\phi/\phi$. In planar counting a diagram with two independent matter boundaries connected by gauge lines is down by a power of $N$ compared with one boundary. Multi-trace vertices can connect boundaries at leading order only as trees after the usual inverse powers of $N$ per extra trace. Vacuum one-point functions of the constituent bilinears vanish. With two external stress insertions a nontrivial surviving tree would therefore require a terminal two-point function of a transverse traceless stress tensor with a scalar bilinear, zero by conformal symmetry. Direct trace terms and improvements vanish in this projection. This explains the addition of the two current normalizations, consistent with the integer-spin planar correlators discussed after Eq. (7.16). The Chern–Simons term is metric independent. These factors give (1).

## A paired bound with explicit loss at finite coupling

The uniform constant is already implicit in the several-flavor statement after (S62) of Kusuki and Tang. In (S61) the bosonic and fermionic weights are interchanged, so adding equal multiplicities cancels the cosine and gives equal scalar and fermion weights. Relative to the free scalar normalization the two thermal weights are 1 and $3/4$, giving $(1+3/4)/2=7/8$. The argument below retains a coupling-dependent deficit that is lost by replacing both contributions by that envelope.

The kernel decreases with $m$ by positivity of the integrand after differentiating the numerator. Therefore $R$ is at most its massless kernel value. Define $u=c^2$ and
$$
 H(m,u)=\frac1{12}\int_m^\infty
 \frac{t(t^2-m^2)\cosh t}{\cosh^2t-u}\,dt .
$$
This is the equal-mass average of the two kernels. It is strictly increasing and strictly convex in $u\in[0,1]$, by the corresponding pointwise facts for $(\cosh^2 t-u)^{-1}$ and integrability at the endpoints. Consequently
$$
 \zeta(3)R\le H(0,u)\le (1-u)H(0,0)+u H(0,1).
$$
Expanding $1/\cosh t$ gives $H(0,0)=\beta(4)=\sum_{n\ge0}(-1)^n/(2n+1)^4$. The expansions at $c=\pm1$ give $K(0,1)=\zeta(3)$ and $K(0,-1)=3\zeta(3)/4$. These termwise integrations are absolutely summable. Thus
$$
 \boxed{\displaystyle R\le\frac78-
 \left(\frac78-\frac{\beta(4)}{\zeta(3)}\right)\sin^2\phi.}           \tag{2}
$$
The universal constant in this paired family is sharp at its free endpoint. The decrease in (2) uses the common coupling and would not follow by independently bounding both species by one. No relation between their masses was needed.

## One chiral multiplet

At the $\mathcal N=2$ point Eq. (7.16) gives $m_B=m_F=m$ and, setting $y=\sin\phi$,
$$
 m=\frac2\pi\,{\rm Im}\big[\operatorname{Li}_2(e^{-m+i\phi})
                -\operatorname{Li}_2(-e^{-m+i\phi})\big]
   =\frac2\pi\int_m^\infty\arctan\frac{y}{\sinh t}\,dt .             \tag{3}
$$
Indeed the logarithmic derivative of the dilogarithm difference gives the argument of $(1+e^{-t+i\phi})/(1-e^{-t+i\phi})$, whose real part is positive for $t>0$. The integral in (3) is positive and strictly decreasing in $m$, tends to zero at infinity and increases strictly with $y$. It selects a unique nonnegative root, strictly increasing in $y$ and tending to zero as $y\to0$ by dominated convergence. Now
$$
 R=H(m(y),1-y^2)/\zeta(3).
$$
Both arguments move in the direction of strictly decreasing $R$ as $y$ increases. Hence there is a unique minimum at $\lambda=1/2$ and strict monotonicity on both sides. Duality alone would only give the reflection symmetry.

## Endpoint asymptotic

Let $y\downarrow0$. The integral in (3) with lower endpoint zero is $O(y\log(1/y))$ by splitting at $y$ and $1$. Thus $m=O(y\log(1/y))$. On $[\max(m,y),1]$ the integrand is bounded below by a positive constant times $y/t$. This gives $m\gtrsim y\log(1/y)$ as well, so $m/y\to\infty$. Expanding the arctangent on $[m,\infty)$ now gives
$$
 m=\frac{2y}{\pi}\log\coth(m/2)+O(y^3/m^2)
     \sim\frac{2y}{\pi}\log(1/y).
$$
At $u=1$, integration of the mass derivative gives
$$
 H(0,1)-H(m,1)=\frac1{12}m^2\log(1/m)+O(m^2).
$$
In detail, $-\partial_m H(m,1)$ is $m/6$ times the integral from $m$ to infinity of $t\cosh t/\sinh^2t$, equal inside the integral to $1/t+O(t)$ near zero. The additional change from $u=1$ to $1-y^2$ is at most $O(y^2(1+\log(1/m)))$, since the difference of the two integrands is bounded by a constant times $y^2/t$ for $m<t<1$ and has an integrable exponential tail of order $y^2$. This change is subleading. Using $y\sim\pi\lambda$ proves
$$
 \frac78-R\sim\frac{\lambda^2\log^3(1/\lambda)}{3\zeta(3)}
 \quad (\lambda\downarrow0).
$$
The dual endpoint follows by reflection. The unrestricted conjecture, finite-$N$ corrections and possible phases outside the assumed thermodynamics are not addressed.

## Sources

- [Kusuki and Tang, Entanglement Bounds on Cardy Growth in Higher Dimensions, Supplement S4, (S57)–(S62)](https://arxiv.org/abs/2610.37449)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091520/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15278)

Herzog and Stergiou, [The Free Scalar as a Thermal Envelope for Three-Dimensional CFTs](https://arxiv.org/pdf/2610.33179), Supplement Eqs. (S54)–(S57), derive the positive thermal kernel and the bounds in the individual single-species theories. Aharony, Giombi, Gur-Ari, Maldacena and Yacoby, [The Thermal Free Energy in Large N Chern-Simons-Matter Theories](https://arxiv.org/pdf/1211.4843), §§6–7, especially Eqs. (7.1)–(7.3), (7.13)–(7.16), give the mixed thermodynamics and self-duality used here. The coupling-dependent paired inequality and analysis of the normalized self-dual curve are the present additions.
