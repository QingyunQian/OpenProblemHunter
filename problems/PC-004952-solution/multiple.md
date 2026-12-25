# Repeated changes in which signal is larger

The [unique crossing above the dipole](radiation.md) uses $`A/L=2`$ and pure radiation. The amplitude ratio matters even when the coupling and the background field are monotonic. In particular, repeated sign changes need neither a turning field nor zeros of the response.

## 1. Three crossings at a large angular scale

Keep the radiation example and set $`A/L=6`$, $`\ell=5`$. **There are exactly three positive crossings**. In increasing redshift they are

```math
1.388233096625,\qquad 1.625599905436,\qquad 1.954070529649
```

within $`10^{-12}`$. Drift wins first, then fluctuations, then drift, then fluctuations. Equality holds at each transition and at the degenerate shell $`z=0`$.

To verify this use $`p=\ell(\ell+1)=30`$, $`u=1/z`$, $`F=1-[u/(1+u)]^4`$. For $`z\le1.01`$, the Bessel bound in Section 3 of [the radiation proof](radiation.md) gives $`36G_5^2\le(6/7)z^2<F^2`$ for positive redshift. Indeed $`F/z\ge15/16`$ up to 1 and $`F\ge15/16`$ thereafter. For $`z\ge4`$ even $`2G_5>F`$ by the previous theorem. On the remaining interval put

```math
J(u)=u^2(36G_5^2-F^2)
 =720[2T_0-T_u-T_{-u}]-u^2F^2,\qquad
 T_s=\int_0^1 P_5(1-2v^2)f(v+s)\,dv
```

using (1) there, with $`f(w)=w^3\ln|w|`$. Integrate exactly after expanding the polynomial in $`w=v+s`$. For the derivative of $`T_s`$ differentiate the kernel first. For $`w^i f'(w)`$ the continuous primitive is

```math
\frac{w^{i+3}}{i+3}\left(3\ln|w|+1-\frac3{i+3}\right).
```

It is zero at the origin, so the formula applies across the internal logarithm.

Here $`|J''|<84`$. In fact

```math
u^2G_5^2=p\int_0^\infty j_5(t)^2(1-\cos(2ut))\,dt/t^3
```

has second derivative bounded in absolute value by $`4p\int_0^\infty j_5^2dt/t=2`$. On $`0\le u\le1`$ use $`|F|\le1`$, $`|uF'|\le1/4`$ and $`|u^2F''|\le 2`$ by differentiation. Then $`|(u^2F^2)''|\le 2+8/4+2(1/16+2)`$, giving the claimed bound.

[three.py](three.py) checks the closed interval $`[1/4,100/101]`$ by adaptive bisection and Arb ball arithmetic. For midpoint $`m`$ and radius $`d`$, the test $`|J(m)|>d(|J'(m)|+42d)`$ excludes a root by Taylor's theorem. The test $`|J'(m)|>84d`$ proves strict monotonicity, in which case the strict endpoint signs count the roots. Both tests allow for all arithmetic uncertainties. There are 22 terminal intervals. Isolating the three roots further by bisection gives the [enclosures and direct signs](three.txt).

## 2. Mixed expansion history

There is a similar phenomenon for the two fields evolving in a radiation, matter and cosmological constant background in [the calculation](proof.md). Here are numerical signed differences $`15G_{10}-F`$ with zero tilt and no cutoff.

| $`z`$ | linear potential | quadratic potential |
|---:|---:|---:|
| 9.5 | −.01828311 | −.01823658 |
| 10.5 | +.01826974 | +.01832980 |
| 12.5 | −.00556840 | −.00557540 |
| 13.5 | +.03865438 | +.03858193 |

Thus the numerical evidence is for **at least three** transitions in each case at $`A/L=15`$. The [two-grid check](sensitivity.txt) adds the amplitude tail allowance to five times the grid change in $`G_{10}`$, scales by 15 and adds the grid change of $`F`$. This diagnostic is below $`2\times10^{-7}`$ at the four points. The finite-grid errors here are assessed numerically.

## 3. No uniform bound when the multipole and amplitude ratio can vary

This extension goes beyond large angular scales. In **each** of the three models above, with its unbroken scale-invariant initial spectrum and linear coupling, for every integer $`m\ge1`$ there is an amplitude ratio such that **every sufficiently high multipole** has at least $`m`$ changes of winner over positive redshifts. The ratio may depend on $`m`$. Nothing here requires growing absolute field perturbations, since both $`A`$ and $`L`$ can be scaled down together.

**Angular projection limit.** Put $`p=\ell(\ell+1)`$. Give $`t>0`$ the probability density $`2p j_\ell(t)^2/t`$ and set $`S_\ell=\sqrt p/t`$. For fixed $`\nu\ge0`$ and sufficiently large $`\ell`$, the [Bessel integral](endpoints.md) and the gamma duplication and ratio formulas give

```math
\mathbb E S_\ell^\nu=2p^{1+\nu/2}I_\ell(-\nu)
 \longrightarrow
 \frac{\sqrt\pi\,\Gamma(1+\nu/2)}{2\Gamma(3/2+\nu/2)}
 =\int_0^1(1-w^2)^{\nu/2}\,dw.
```

Hence $`S_\ell`$ converges in distribution to $`\sqrt{1-U^2}`$ for $`U`$ uniform on $`[0,1]`$. Indeed a bounded second moment along the tail gives tightness, higher moments give uniform integrability of every fixed power along a sufficiently late tail, and the limiting moments force support on $`[0,1]`$ by the high even moments. On that interval polynomials determine the distribution.

For any fixed $`q>0`$ take the unique redshift with $`\sqrt p\,y/r=q`$. Then $`y=Yq/(\sqrt p+q)`$ with $`Y`$ today's conformal time. Thus $`F\to1`$ and $`ky=q/S_\ell`$ for $`k=t/r`$. On compact positive $`ky`$ intervals, $`T(k,y)-\operatorname{sinc}(ky)\to0`$ uniformly by the [retarded equation](endpoints.md), since $`a(y)=c_r y+O(y^2)`$, the integrand before multiplying by $`1/k`$ is bounded and $`1/k=O(y)`$. Use $`|T|\le1`$ and the absence of an atom at zero of the limiting law to discard the complement of compact subintervals of $`0<S_\ell<\infty`$ with arbitrarily small limiting error. Consequently

```math
G_\ell^2\longrightarrow \Phi(q)=\int_0^1
 \operatorname{sinc}^2\left(\frac q{\sqrt{1-w^2}}\right)dw.
```


**Oscillations.** Write $`2q^2\Phi(q)`$ as $`2/3`$ minus the integral of $`(1-w^2)\cos(2q/\sqrt{1-w^2})`$ on $`[0,1]`$. Substitute $`s^2=2((1-w^2)^{-1/2}-1)`$. The cosine integral becomes

```math
\operatorname{Re}\left(e^{2iq}\int_0^\infty B(s)e^{iqs^2}ds\right),
 \qquad
 B(s)=\frac{s(1+s^2/2)^{-5}}{\sqrt{1-(1+s^2/2)^{-2}}}.
```

At zero $`B(s)=1+O(s^2)`$ with a smooth even extension, and at infinity it decays as $`O(s^{-9})`$. Subtract $`e^{-s^2}`$ from $`B`$. The remainder divided by $`s`$ vanishes at both ends and has integrable derivative by the explicit formula. One integration by parts therefore bounds its oscillatory contribution by $`O(q^{-1})`$. The Gaussian integral is $`\sqrt\pi/(2\sqrt{1-iq})`$ with the branch positive at zero. This proves

```math
\Phi(q)=\frac1{3q^2}-\frac{\sqrt\pi}{4q^{5/2}}\cos(2q+\pi/4)+O(q^{-3}).
```


Choose $`A/L=\sqrt3 Q`$ with $`Q`$ large. Take the first $`m+1`$ consecutive points $`q_j=\pi j/2-\pi/8`$ at or above $`Q`$. There $`q_j=Q+O_m(1)`$, and

```math
3Q^2\Phi(q_j)-1=-\frac{3\sqrt\pi}{4\sqrt Q}(-1)^j+O_m(Q^{-1}).
```

The signs alternate for sufficiently large $`Q`$. Hold such a $`Q`$ fixed. The projection limit at these finitely many points transfers all the strict signs to $`3Q^2 G_\ell^2-F^2`$ for sufficiently large $`\ell`$. The points are ordered in reverse redshift and the amplitudes are continuous by the integrable projection bound after changing to $`t=kr`$. Each consecutive pair therefore exhibits a change of winner.

The effect comes from oscillatory transfer surviving angular averaging. This all-multipole statement uses arbitrarily early shells and high wave numbers. It does not count observable transitions with a fixed source redshift range and a fixed ultraviolet cutoff.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
