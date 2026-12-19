# Separating shell thickness from conductivity by the curvature of the dipole response

[PC-14756 · Separate determination of the thickness and electrical conductivity of Europa’s subsurface ocean](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14756) · Partial result

## Forward problem and inversion

Write $R$ for the outer ocean radius, $a$ for the inner radius in units of $R$, and $s=i\omega\mu_0\sigma R^2$ with positive-time exponential convention. For a uniform axial drive use azimuthal vector potential proportional to $r\sin\theta\,y(r)$ with dimensionless $r$. Quasistatic magnetic diffusion gives $(r^4 y')'=s r^4 y$ in the conductor and zero right side elsewhere. Continuity of the field matches $y,y'$. The inner solution is constant and the exterior one is $1+b/r^3$. Integrating twice from the regular center with the far-field normalization gives
$$y=1-sKy,\quad Kf(r)=\tfrac13\int_a^1 t^4 f(t)\max(r,t)^{-3}dt,\quad b=-\tfrac{s}{3}\int_a^1t^4y(t)dt.$$
Thus $b=-sA+s^2B+\cdots$ with $A=(1-a^5)/15$. Dividing out $A^2$ gives
$$F(a)=B/A^2=\mathbb E[\max(X,Y)^{-3}]
=\frac{10[(1-a^7)/7-a^5(1-a^2)/2]}{(1-a^5)^2},$$
where $X,Y$ are independent with density proportional to $t^4$ on the shell. In the common quantile coupling $X=(a^5+(1-a^5)U)^{1/5}$, both radii strictly increase almost surely. Hence $F$ decreases strictly from $10/7$ to 1. The observed coefficient ratio using $-\Re b/\omega^2$ and $(-\Im b/\omega)^2$ at zero frequency recovers $a$. Then $h=R(1-a)$ and $\sigma$ follows from the linear coefficient.

## Using finite frequencies

Choose a prior cap $\tau_{\max}$ on $\tau=\mu_0\sigma R^2$. Since $\|K\|_\infty\le1/6$, at each frequency with $q=\omega\tau_{\max}/6<1$, errors on the two unsquared features $L=-\Im b/\omega$ and $M=-\Re b/\omega^2$ relative to $\tau A,\tau^2B$ are at most
$$\frac{\tau_{\max}}{15}\frac{q^2}{1-q^2},\qquad
\frac{\tau_{\max}^2}{90}\frac{q^2}{1-q^2}.$$
These follow by summing the omitted odd and even Neumann powers separately. Add the corresponding measurement errors divided by $\omega$ or $\omega^2$ and intersect intervals across harmonics. For positive intervals invert $[M_-/L_+^2,M_+/L_-^2]$ clipped to the allowed range. An empty intersection rejects the assumed response. For radius uncertainty take a union over $R$ after referring the exterior coefficient to that radius. The cost of low frequency is the explicit amplification of measurement error.

## Scope

An insulating core and overburden, constant permeability, uniform ocean conductivity and a corrected external field are assumed. The interval is conditional on data quality in a low-frequency regime. No thickness or conductivity measurement for Europa is claimed.

## Sources

- [Exploring the Interior of Europa with the Europa Clipper](https://link.springer.com/article/10.1007/s11214-023-00990-y)
- [Induced magnetic moments from a nearly spherical ocean](https://pmc.ncbi.nlm.nih.gov/articles/PMC8819694/)
