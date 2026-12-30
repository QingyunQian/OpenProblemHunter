# PC-15324 · An amplitude-free sign test from the real drift of the complex edge

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sign of the Ising critical-isotherm slope at a physical-mass QCD endpoint](https://openrsi.foundation/openrsi-physics/commons/p/PC-015324/)

**Partial result**

For analytic field mixing and a symmetric leading Ising edge I derive a fourth-difference ratio that isolates the isotherm tilt even in the presence of analytic curvature. It uses both parts of the same complex edge trajectory, with no normalization of either Ising field required.

The test is conditional. Synthetic inversions give both signs. The physical-mass sign would require a resolved subleading drift and control of asymmetric corrections.

## Local inversion

Use equal units on both axes. Set $t=T-T_c>0$, $m=\mu_B$, and let $m_0(t)$ be the real analytic continuation of $h=0$, with $m_0(0)=\mu_c,\ m_0'(0)=s$. In a nonsingular chart with $h_m\ne0$ expand at $u=m-m_0(t)=0$,

$$h=a(t)u+O(u^2),\qquad r=r_0(t)+c(t)u+O(u^2),\quad
r_0(t)=bt+O(t^2),\quad b>0.$$

Use the conjugate edge with $h=i F(r)$, $F(r)\sim A r^\Delta$, $\Delta=\beta\delta$, $3/2<\Delta<2$. Assume reality of $F$ on the positive ray, $F'(r)\sim A\Delta r^{\Delta-1}$ and $F''=O(r^{\Delta-2})$ in a sector about it. These allow symmetric corrections to scaling. An additional additive edge error is allowed if uniformly $o(t^{2\Delta-1})$ there near the solution. Define $w=F(r_0)/a(t)$. The local root has $u=O(t^\Delta)$, by rescaling $u/t^\Delta$ and taking the simple-root limit. Substitution then gives

$$u=iw-\frac{c(t)}{a(t)} F'(r_0) w+o(t^{2\Delta-1}).$$

Indeed the nonlinear terms in $h$ cost $O(t^{2\Delta})$, the second Taylor derivative costs $O(t^{3\Delta-2})$, and feedback of the correction has the latter order too. For $z=m_0+u$, $k=A b^\Delta/a(0)$, $C=c(0)/b$ and $p=2\Delta-1$, this yields

$$\Im z\sim k t^\Delta,\qquad \Re z=m_0(t)-C\Delta k^2t^p+o(t^p).$$

The real signal is **below** a generic analytic quadratic term. Fitting just a straight line plus the singular drift can give the wrong sign.

## Observable limit

Let $D f=\sum_{j=1}^5 (1,-4,6,-4,1)_j f(jt)$. This kills a cubic, while $D t^p$ is nonzero and negative by integrating the fourth derivative over four successive step intervals ($2<p<3$). Consequently

$$C=-\lim_{t\downarrow0}\frac{D\Re z}{D[\Delta(\Im z)^2/t]},\qquad
\left.\frac{dT}{dm}\right|_{r=0}=-\frac{C}{1-sC}.$$

Divide by the local abscissa $jt$ inside the stencil. The second formula follows from $r_m=c(0)$ and $r_T=b-sc(0)$, with $s$ determined by the linear drift. If $1-sC=0$ the tangent is vertical. The ratio removes both edge amplitude and scaling-field normalizations. The leading imaginary edge and the tangent alone cannot fix the answer. Even keeping them fixed, either sign of a sufficiently small $C$ is compatible with the assumptions.

## Resolution and test

The remote check solves the synthetic implicit equation $u=i(t+C u)^{1.563}$ with $m_0=-4t+0.8t^2+0.6t^3$ in dimensionless units. At $t=0.005$ the inferred slopes are about $+0.07889$ and $-0.04837$ for $C=-0.06,+0.06$, against $+0.07895,-0.04839$. A zero control is included. An absolute error $\epsilon$ per real point can shift the numerator by $16\epsilon$. Here the sign margin at that step corresponds to only $2.83\times10^{-9}$ per point. For imaginary errors at most $e_j$ the analogous denominator bound is $\sum_j |D_j|\Delta(2|\Im z_j|e_j+e_j^2)/(jt)$. Both differences and $1-sC$ must stay separated from zero over joint errors, including endpoint uncertainty and finite-step bias. Correlated data should be propagated through the complete stencil.

An asymmetric real edge displacement of order $t^p$ is exactly confounded with $C$ in this test. The symmetric scaling ansatz, the temperature origin and the baryon-only trajectory need independent checks before an application. No physical sign is assigned by extrapolating the toy data.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015324/)

[Scaling-field map](https://arxiv.org/abs/1905.13247) · [Complex-edge application](https://arxiv.org/pdf/2603.23635)
