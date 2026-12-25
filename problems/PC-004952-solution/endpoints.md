# Spectral tilt, near and far shells, and a physical wave-number cutoff

Use the definitions, units and both scalar evolutions of the [main calculation](proof.md), with nonzero $`\Omega_r`$. Replace the initial power per log interval by $`A^2(k/k_*)^s`$, $`-1<s<1`$, $`k_*>0`$. Define $`G_\ell`$ with this shape factor but without $`A^2`$. Here $`s`$ is an input tilt of this field's fluctuations. It is not inferred from the observed curvature spectrum. Below I give endpoint criteria and test how changing the tilt affects the finite redshift comparison.

Put $`p=\ell(\ell+1)`$, $`Y=y(1)`$, $`r=Y-y`$ and $`c_r=\sqrt{\Omega_r}`$. Use

```math
I_\ell(s)=\int_0^\infty j_\ell(t)^2t^{s-1}dt
 =\frac{\pi\,2^{s-3}\Gamma(2-s)\Gamma(\ell+s/2)}
 {\Gamma((3-s)/2)^2\Gamma(\ell+2-s/2)}
 \quad(-2\ell<s<2).
```

This is [the equal-argument Bessel integral](https://dlmf.nist.gov/10.22.E57) with order $`\ell+1/2`$ and exponent $`2-s`$.

## 1. Nearby shells, $`r\to0`$

For an unbroken power law, all $`\ell\ge2`$ and also $`\ell=1`$ if $`s>0`$ satisfy

```math
G_\ell^2 \sim p c_r^2 k_*^{-s} r^{2-s} I_\ell(s-2). \tag{1}
```

For a flat spectrum this gives $`G_\ell/r\to c_r/\sqrt{3(\ell-1)(\ell+2)}`$ at $`\ell\ge2`$. The remaining dipole cases are

```math
\begin{aligned}
 s=0:\qquad &G_1^2=\frac{2c_r^2}{9}r^2\ln(1/r)+O(r^2),\\
 -1<s<0:\qquad &\lim_{r\to0}G_1^2/r^2
 =\frac{4 k_*^{-s}}9\int_0^\infty k^{1+s}T(k,Y)^2dk .
 \end{aligned} \tag{2}
```

Thus for linear coupling and a nonzero present field velocity $`v_0=|\dot{\bar\phi}(Y)|`$, compare $`A G_\ell/r`$ with $`v_0`$ in this limit. At $`\ell\ge2`$ for red tilt the drift wins sufficiently near today, whereas for blue tilt the fluctuations win. For a flat spectrum, the threshold on $`A`$ tends to $`v_0\sqrt{3(\ell-1)(\ell+2)}/c_r`$. The flat-spectrum dipole will eventually favor fluctuations for any $`A>0`$ in this idealization. These are statements about a shrinking shell at positive redshift. At zero radius the angular amplitudes vanish.

**Proof.** Put $`v=aT`$ as in the tail estimate of the main calculation. Its regular initial conditions are $`v(0)=0`$, $`\dot v(0)=c_r`$. The retarded oscillator equation gives

```math
v(y)=c_r\frac{\sin(ky)}k+
 \frac1k\int_0^y\sin(k(y-t))
 \left(\frac{\ddot a(t)}{a(t)}-\mu^2 a(t)^2\right)v(t)dt .
```

Here the coefficient is $`O(1/t)`$ on $`0<t\le Y`$. First use $`|T|\le1`$ and $`a=O(t)`$ to get $`|kv|\le C`$. Substituting $`|v(t)|\le C\min(t,1/k)`$ back into the same equation gives

```math
v(y)=c_r\sin(ky)/k+O((1+\ln(1+ky))/k^2)
```

uniformly for $`k\ge1`$. In the shell integral use $`t=kr`$. For $`y`$ near today $`|kT|`$ is uniformly bounded. The weight $`t^{s-3}j_\ell(t)^2`$ is integrable exactly in the cases of (1) within our tilt range. At fixed $`t>0`$ replace $`kT`$ by $`c_r\sin(ty/r)/a(y)`$ with vanishing error. Dominated convergence on the difference and oscillatory averaging of $`\sin^2`$ give (1).

For $`\ell=1,s=0`$ the contributions $`k<1`$ and $`k>1/r`$ are each $`O(r^2)`$. On $`1\le k\le1/r`$ replace $`j_1(kr)`$ by $`kr/3`$ and $`kT`$ by the leading sine above. The cubic Bessel remainder and the integrable high-frequency correction in the logarithmic measure cost $`O(r^2)`$. Then $`\int_1^{1/r}\sin^2(ky)\,dk/k=\ln(1/r)/2+O(1)`$, and $`a(y)=1+O(r)`$. For red tilt use $`|j_1(kr)|\le Ckr`$ and dominated convergence in $`k`$ directly. This proves (2).

A **fixed finite UV cutoff** $`K`$ changes the order of limits. For every $`\ell\ge1`$,

```math
\lim_{r\to0}G_\ell^2/r^{2\ell}
 =\frac{2p k_*^{-s}}{[(2\ell+1)!!]^2}
   \int_0^K k^{2\ell+s-1}T(k,Y)^2\,dk .
```

This follows by the Taylor expansion on a bounded range. In particular the logarithmic dipole enhancement is cut off. A finite lower cutoff may likewise be included by changing the integration range. There is no implication of a measured dipole at an extremely small redshift.

## 2. Early shells, $`y\to0`$

Let $`\lambda=y/r`$, and set $`B_\ell^2(r)=2p(k_*r)^{-s} I_\ell(s)`$, the frozen spectrum on the **same** sphere. The leading approach to it is

```math
(k_*r)^s (B_\ell^2(r)-G_\ell^2)\ \sim\
 \begin{cases}
 (2p/3) I_\ell(s+2)\lambda^2,&-1<s<0,\\
 (p/3)\lambda^2\ln(1/\lambda),&s=0,\\
 p\lambda^{2-s}\displaystyle\int_0^\infty v^{s-3}(1-\operatorname{sinc}^2v)\,dv,&0<s<1 .
 \end{cases} \tag{3}
```

For a nonzero homogeneous excursion and linear coupling the limiting comparison is $`A B_\ell(Y)`$ against $`L`$. In particular **at equality** in this limiting comparison the sign for all sufficiently high finite redshifts can still be resolved. Both regular backgrounds give $`F=1+O(y^4)`$. For $`s\ne0`$, $`B_\ell^2(r)/B_\ell^2(Y)=1+sy/Y+O(y^2)`$, which dominates the transfer correction. Blue tilt gives a larger angular signal and red tilt gives a larger drift at equality. For $`s=0`$ the logarithmic transfer loss dominates the homogeneous correction and the drift wins.

**Proof.** Integrating $`(a^2\dot T)^{\displaystyle\cdot}=-a^2(k^2+\mu^2a^2)T`$ twice gives $`0\le 1-T^2\le C\min(1,k^2 y^2+y^4)`$. For $`ky\le1`$, use $`a(t)=c_r t+O(t^2)`$ and the same two integrations once more to obtain

```math
1-T(k,y)^2=k^2y^2/3+O(k^2y^3+k^4y^4+y^4).
```

The analogous integral for the homogeneous source gives its $`O(y^4)`$ departure from the initial value. For red tilt, divide the shell loss by $`\lambda^2`$ and pass to the limit with $`t=kr`$ using the first bound. For zero tilt on $`t\le1/\lambda`$ use the expansion. The errors integrate to $`O(\lambda^2)`$, as does the higher-frequency tail since $`j_\ell(t)=O(1/t)`$ there. The leading term uses
$`\int_0^{1/\lambda} t\,j_\ell(t)^2dt=\tfrac12\ln(1/\lambda)+O(1)`$
by the leading sine at large $`t`$.

For blue tilt set $`v=ky`$. At fixed $`v>0`$, $`T(v/y,y)\to\operatorname{sinc}v`$ by the retarded equation above with $`|aT|\le C y`$ near zero (and $`|a(t)T|\le C t`$ inside the integral). The scaled projection $`(v/\lambda)^2j_\ell(v/\lambda)^2`$ is uniformly bounded and equals $`\sin^2(v/\lambda-\ell\pi/2)+o(1)`$ at fixed positive $`v`$. The region $`v<\lambda`$ contributes $`O(\lambda^2)`$ to the unscaled loss by the small-$`ky`$ bound. For $`v\ge\lambda`$, after dividing by $`\lambda^{2-s}`$ the envelope is a constant times $`v^{s-3}\min(v^2,1)`$. It is integrable. Dominated convergence on the errors and averaging of the squared sine give the last line of (3).

## 3. Finite-redshift sensitivity

Use $`k_*=H_0`$ with light speed one, $`A/L=2`$ and either of the two main field evolutions. The figures below use the same dimensionless $`k`$ as the main computation. At $`\ell=10`$ both models show a change of sign in the following numerical intervals. Values in the last column agree between the two models to the precision shown.

| tilt | upper cutoff | redshift bracket | $`G_{10}`$ at 1100 |
|---:|---:|---:|---:|
| $`-0.035`$ | none | 43.88–44.67 | .95479 |
| 0 | none | 42.37–43.13 | .97954 |
| $`+0.035`$ | none | 40.92–41.65 | 1.00499 |
| 0 | 16 | 42.37–43.13 | .97469 |

Thus even the ordering at recombination for $`A/L=1`$ depends on spectral shape. For instance the blue row at $`\ell=10`$ favors fluctuations, while the flat row favors drift. The dipole shows a different tilt dependence for this choice of pivot. At $`z=1100`$ its $`G_1`$ is about 1.01150 for red tilt and 0.98774 for blue tilt.

[sensitivity.py](sensitivity.py) uses 401 geometric redshifts from 1 to 1100 plus ten fixed interior values, for each model. The first integration interval uses $`k=t^4`$ and triple the quadrature order for tilted endpoint behavior. The main tail allowance on $`G_\ell^2`$ is multiplied by $`2K^s/(2-s)`$ at truncation $`K`$ for the uncut spectra by integrating $`k^{s-3}`$. The largest observed grid change in $`G_\ell`$ is below $`3.7\,10^{-7}`$ and the largest amplitude tail allowance below $`1.3\,10^{-6}`$. The script compares signs at actual grid points before rounding the brackets outwards, and also checks four of the [radiation crossings](radiation.md) by direct Bessel integration. These grid checks do not establish uniqueness for the mixed expansion history. See [output](sensitivity.txt).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
