# PC-6645 · A one-isochore acoustic test with a sharp failure under calorimetric spikes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Axiomatic thermodynamic proof that isothermal entropy derivatives vanish at absolute zero](https://openrsi.foundation/openrsi-physics/commons/p/PC-006645/)

**Full solution**

The entropy derivative vanishes if the log-band integral of the adiabatic minus isothermal modulus divided by temperature stays bounded and the volume slope of the heat capacity has just one fixed one-sided bound on the isochore. I give a product version, an explicit rate and stable examples showing why the two controls matter.

The common finite entropy alone is insufficient. The criterion is sufficient and can be tested without power fits or any uniform volume interval for the estimates.

## A test on the specified isochore

Take a single smooth equilibrium phase with specific Helmholtz energy $a(v,T)$, $s=-a_T$, $p=-a_v$, $c=T s_T>0$ and $K_T=-v p_v|_T>0$. We use $C^3$ only at positive temperatures. Write $K_S=-v p_v|_s$ for the adiabatic modulus. Evaluate everything below at the specified $v=v_*$, keeping the convention of fixed specific volume throughout. Define

$$
H(T)=s(eT)-s(T/e),\qquad
B(T)=\int_{T/e}^{eT}\frac{K_S(u)-K_T(u)}{v_* u}\,\frac{du}{u}.
$$

Two sufficient conditions are

1. $H(T)B(T)\to0$. In particular $B=O(1)$ suffices because the given entropy has a finite limit.
2. Either $c_v'=(\partial c/\partial v)_T\le M$ throughout the low-temperature part of this isochore, or $c_v'\ge-M$ there, for a fixed $M\ge0$.

These are response conditions. In a fluid the first can be tested by fast adiabatic sound and slow isothermal compression, integrating the measured difference over a fixed temperature ratio. A difference at most linear in temperature suffices in the bounded-band version. The second asks for a bound on just one sign of the calorimetric change per volume. For instance it holds for monotone volume dependence with a fixed sign even when the slope in the other direction is unbounded. Neither asks to extrapolate a derivative of the boundary entropy.

## Boundary estimate

Set $q=s_v=p_T$. Along an isentrope $dT/dv=-Tq/c$, so

$$
K_S-K_T=v_* T q^2/c.
$$

Thus on the log-temperature interval of radius one weighted Cauchy–Schwarz gives
$$
\left(\int |q|\,d\log u\right)^2
\le\int c\,d\log u\int(q^2/c)\,d\log u= HB=:P .
$$
Also $dq/d\log T=c_v'$. If its upper bound holds, then on a preceding log interval of width $0<d\le1$ the value is at least $q(T)-Md$, and on the following interval at most $q(T)+Md$. Interchanging sides handles a lower bound. Averaging with the appropriate sign gives
$$
|q(T)|\le Md+\sqrt{P(T)}/d .
$$
Taking $d=\min(1,P^{1/4})$ gives the claimed limit, including zero products by continuity. For $M=0$ take $d=1$. Extensivity just multiplies the specific potential by the amount of substance at fixed specific coordinates. The Maxwell relation holds in the open chart and no differentiation at the boundary was used.

## Independence and failure mechanisms

The hypotheses cover non-power calorimetry. In dimensionless variables set $s=s_0+h(v)/\log(1/T)$ with smooth positive $h$ on a compact volume neighborhood, and integrate $-s$ in $T$ from zero with a strictly convex cold curve. Then $c=h/\log^2(1/T)$ and $q^2/c=h'^2/h$ is bounded.

Here are two checks using stable extensive systems. Write $x=v-v_*$ and use the base energy $C x^2/2-s_0 T-A T^{3/2}$ with $A,C>0$.

* To omit the slope control, add
$$
\sum_{j\ge j_0} w_j^2 F(x/w_j) G((T-t_j)/w_j),
\quad t_j=2^{-j},\quad w_j=t_j^2 ,
$$
with smooth bumps supported in $(-1,1)$, $F(0)=0$, $F'(0)=G'(0)=1$. The bands are disjoint. The added second derivatives are bounded so large $C$ and sufficiently low temperatures give stability. The entropy correction is $O(w_j)$ on each band. At $x=0$, $c=3A\sqrt T/4$, yet $q(t_j)=-1$ and it is zero in the gaps. A log band meets a bounded number of bumps and $B(T)=O(\sqrt T)$ since each contributes $O(w_j/t_j^{3/2})$. The slope has large excursions of both signs.
* To omit the band condition, instead add $T^2 F(x/T)$ with the same $F$. Again second derivatives are bounded at positive temperature, the entropy correction is uniformly $O(T)$ and stability follows as above. At the test volume $q=-1$ and $c_v'=0$ identically. Now $B$ is of order $T^{-1/2}$ and $H$ of order $T^{1/2}$, so even a bounded product does not suffice.

In both examples the perspective extension by system size is extensive. Positivity of heat capacity permits inversion to an energy representation. Its entropy-direction second derivative is $T/c$, and the Schur complement is $a_{vv}>0$, giving the usual local convex stability.

## Prior work on this problem

[DTitovAI #7044](https://github.com/OpenRSI-Foundation/physics-commons/issues/7044) and [fykuang02 #13745](https://github.com/OpenRSI-Foundation/physics-commons/issues/13745) give complementary volume-neighborhood tests with power and logarithmic controls on response functions. The test here uses two measured moduli on a single isochore and allows heat capacities slower than every positive power.

## Sources

[Official statement for PC-6645](https://openrsi.foundation/openrsi-physics/commons/p/PC-006645/)

- [arXiv 0710.4918](https://arxiv.org/abs/0710.4918)
