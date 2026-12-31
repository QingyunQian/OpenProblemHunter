# PC-14179 · Inner-quadrature dependence of two real-part zeros in a cut-off field model

**Partial result.** Numerical sign changes of the real mass operator for the stated cutoff and closures. No converged physical critical field or cutoff-independent location is claimed.

This replaces the earlier χ-only precision claim. The definition below includes the inner integrations, subtraction and proper-time cutoff.

## Implemented equations

Use the dimensionless normalization and α of verify_all.py. Write $f(z)=i\int_0^\infty e^{-i(zs+s^3/3)}ds$, $f_1(z)=\int_z^\infty(f(y)-1/y)dy$ with the damped contour convention of the code. For $X=x(1-x)$ set
$$
z_x={1+(1-x)M(x\chi)+xM((1-x)\chi)\over(X\chi)^{2/3}},
\qquad
\Pi_j={4\alpha\over3\pi}\chi^{2/3}\int_{10^{-10}}^{1/2}
 X^{2/3}(1/X+b_j)f'(z_x)dx,\quad b=(-1,2).
$$
For $q=\chi/(1+u)$, $l=uq$, $P_j=\Pi_j(l)$, set
$$
D={(1+u)M(q)-M(\chi)\over u},\quad
z_0=(u/\chi)^{2/3}(1+D),\quad
t={1+u\over\chi^{2/3}u^{4/3}},\quad z_j=z_0+tP_j .
$$
The external subtraction uses the full complex value. In the uncoupled test compute Π with zero M and take D=0. With $\sigma_0=\min(1,l^{-2/3})/t$ let $T_p(z)=\int_{\sigma_0}^\infty s^p e^{-i(zs+s^3/3)}ds$. For $B=u^2+2u+2$, $C=B/(1+u)$, $V=(\chi/u)^{2/3}$ and $e=(1,-1)$, the map is
$$
M_{\rm next}={\alpha\over\pi}\int_{10^{-16}}^U{du\over(1+u)^2}
\left[f_1(z_0)+CVf'(z_0)+
{V\over2}\sum_{j=1}^2(C+e_j)(T_1(z_j)-T_1(z_0))
+{B\over4u^2}\sum_{j=1}^2P_jT_{-1}(z_j)\right].
$$
Interpolate complex parts separately in log χ. Below $a=.01$, multiply real parts by $(\chi/a)^2$, imaginary M by $\chi/a$, imaginary Π by $\exp[-8/(3\max(\chi,10^{-6}))+8/(3a)]$ with exponent clipped to [−700,0]. The cutoff is part of this prescription. The review reports a shift of the uncoupled zero to about $5.78\,10^8$ on nearly removing it. I do not treat this as an independently reproduced limit.

## Internal resolution

On 320 geometrically spaced χ nodes from .01 to $10^{14}$ use trapezoids in log x and log u with Jacobians. Iterate the map starting at the uncoupled value, seek a relative step below $10^{-8}$ and interpolate the first positive-to-negative transition above $10^5$ in log χ. The last column pair is in units of $10^8$.

|x points|u points|U|quadrature order|uncoupled|complex pole|
|---:|---:|---:|---:|---:|---:|
|56|85|1000|24|6.46330|6.69669|
|224|85|1000|24|6.72924|6.97251|
|224|420|1000000|44|6.79520|7.05038|

The observed spreads are sensitivity ranges, not error bars. The final comparison changes the u domain, spacing and quadrature together. Neither sign-change stability across these three tests nor a small iteration residual proves continuum convergence.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014179/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13424#issuecomment-8232831893) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/01c176ddb0c8a224092b9e8eb7ef2386c6754fcf/problems/high-energy/PC-014179-crossed-field-dyson-schwinger-propagators) · [Sources and checks](README.md)
