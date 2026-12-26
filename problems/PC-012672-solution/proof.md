# Exact equality and reversal on a common Airy cycle

**No.** Even the positive cosh potential allows reversal if the boundary prescription includes an appropriate fixed lapse cycle. I specify the cycle because comparing two formal actions alone would leave a thimble question open. The cycle is different from the near-horizontal choice discussed in [Jonas, Lehners and Meyer](https://arxiv.org/abs/2112.07986). I make no claim that both saddles occur on that choice for the data below.

## Mixed boundary problem

Use the normalization of [Jonas et al., Eqs. (6)–(24), (36)](https://scoap3-prod-backend.s3.cern.ch/media/files/68283/10.1103/PhysRevD.105.043529.pdf). Set $`V=\cosh(2\phi)`$ and

```math
x=a^2\cosh(2\phi),\quad y=a^2\sinh(2\phi),\qquad
 P=\dot x(0)/(2N),\quad Q=\dot y(0)/(2N).
```

Thus $`P`$ is their constant $`\Pi_x`$, the negative of the time-dependent canonical $`\Pi_x(0)`$. Fix $`P,Q`$ with $`P^2-Q^2=-1`$, $`\operatorname{Im}P>0`$. The final data are $`x(1)=X,\ y(1)=Y`$. The mixed action is

```math
2S=\int_0^1\left[\frac{\dot y^2-\dot x^2}{4N}+N(1-x)\right]d\tau
 -\left.\frac{x\dot x-y\dot y}{2N}\right|_0 .
```

The exact histories and reduced action are

```math
x=x_0+2NP\tau+N^2\tau^2,\qquad y=y_0+2NQ\tau,\qquad
 x_0=X-N^2-2NP,\quad y_0=Y-2NQ ,
```


```math
S(N)=N^3/6+PN^2/2-XN/2+(YQ-XP)/2 .
```

In particular $`S'=-x_0/2`$. The mixed Gaussian fluctuations give a common constant in the lapse integral, so the reduced exponent is an entire cubic with no intervening lapse singularity.

## Real final data and regular saddles

Take $`A>0`$, $`0<B<1`$ and prescribe

```math
X=2+A^2-B^2,\quad Y=2\sqrt{(1+A^2)(1-B^2)},\quad
 c=A-iB,\quad P=(X-c^2)/(2c),\quad Q=Y/(2c).
```

Then $`X>Y>0`$, $`X^2-Y^2=(A^2+B^2)^2`$. Thus $`a_f^2=A^2+B^2`$ and $`\phi_f=\tfrac12\operatorname{arctanh}(Y/X)`$ are real. Also $`Pc=1+iAB`$, giving the required regularity relation and $`\operatorname{Im}P=B(1+A^2)/(A^2+B^2)>0`$. The stationary lapses are

```math
N_c=c,\qquad N_u=-X/c .
```

At $`N_c`$, both $`x_0,y_0`$ vanish. At $`N_u`$, $`x_0=0`$ but $`y_0=Y(1+X/c^2)\ne0`$. Thus $`a(0)\ne0`$ there and $`\cosh(2\phi(0))=0`$.

These histories are regular all the way from the specified real sheet at the final end. At $`N_c`$,

```math
x\pm y=\tau[X\pm Y-c^2(1-\tau)] .
```

The brackets never vanish on the real interval. Their product at the origin is $`-4c^2`$, so $`a^2=\pm 2ic\tau+O(\tau^2)`$ and $`\phi`$ is analytic there. In complex proper time $`ds=N\,d\tau/a`$ this is the regular cap $`a=\pm is+O(s^3)`$ with scalar even in $`s`$. At $`N_u`$ one has

```math
x\pm y=X\tau\pm Y + (X/c^2)(1-\tau)(\pm Y-X\tau).
```

Since $`\operatorname{Im}(1/c^2)>0`$, possible real zeros require $`\tau=1`$ or $`X\tau=\pm Y`$. Neither makes the expression zero. Hence logarithms of $`x\pm y`$ can be continued from the real endpoint, with finite $`\phi`$ and nonzero $`a`$ throughout the unclosed saddle.

## Weights and simultaneous contribution

Writing $`z=N+P`$, one has

```math
d=(N_c-N_u)/2=\frac{A(1+A^2)+iB(1-B^2)}{A^2+B^2},\qquad
 S=C+(z^3-3d^2z)/6 .
```

The closed saddle is at $`z=d`$. The ratio of the **unclosed to closed** leading magnitudes is

```math
\frac{w_u}{w_c}=\exp\!\left[\frac{\operatorname{Im}(S_c-S_u)}{\hbar}\right]
 =\exp\!\left[-\frac{2}{3\hbar}\operatorname{Im}(d^3)\right].
```

Equality occurs for $`\arg d=\pi/3`$, i.e. $`\sqrt3 A(1+A^2)=B(1-B^2)`$, with a unique positive $`A`$ for each $`B`$. For a strict example take

```math
A=1/6,\quad B=1/2,\quad X=16/9,\quad Y=\sqrt{111}/6,\quad
 d=37/60+27i/20 .
```

Then $`w_u/w_c=\exp[1227/(2000\hbar)]`$. These are interior data of region I of the cited paper since $`a_f^2\cosh^2\phi_f=1+A^2`$ and $`a_f^2\sinh^2\phi_f=1-B^2`$. The action comparison can therefore change sign within that region, an issue relevant to the discussion of their Fig. 5. Selection of saddles by a contour is a separate question.

Choose **one cycle**, with incoming and outgoing ends given by

```math
N=-P+e^{i\pi/3}u,\quad
 u:\ \infty e^{i(\pi+\delta)}\longrightarrow 0\longrightarrow
 \infty e^{-i\delta},\qquad 0<\delta<\pi/6 .
```

The finite translation by $`-P`$ can be dropped by deformation, so the cycle class is even independent of the data. With $`D=e^{-i\pi/3}d`$ the nonconstant exponent becomes $`-i(u^3-3D^2u)/(6\hbar)`$ and both tails decay. This gives, up to the common prefactor,

```math
e^{iC/\hbar}e^{i\pi/3}2\pi(2\hbar)^{1/3}
 \operatorname{Ai}\!\left(-D^2/(2\hbar)^{2/3}\right)
```

by the [Airy contour integral](https://dlmf.nist.gov/9.5). At equality $`D>0`$, the oscillatory real $`u`$ contour obtained by taking the ray tilts to zero has two ordinary stationary points $`\pm D`$, each with nonzero coefficient. For fixed $`B=1/2`$ decrease $`A`$ continuously from equality to $`1/6`$. There is no collision and no Stokes jump. A connecting gradient trajectory of $`\operatorname{Re}(iS)`$ would require equal $`\operatorname{Re} S`$ at the saddles, but $`\operatorname{Re}(d^3)<0`$ throughout $`\pi/3\le\arg d<\pi/2`$. There are no other critical points, and the cubic decay sectors are fixed. Thus **both** coefficients stay nonzero through the strict example. The cycle requires no separate choice of momenta, action constant or integration path for either saddle.

## Potential dependence and scope

The same exact cycle construction works for every

```math
V(\phi)=\lambda\cosh(2(\phi-\phi_*)),\qquad \lambda>0,\quad\phi_*\in\mathbb R .
```

Use the shifted field in $`x,y`$ and rescale $`(x,y,N)`$ by $`\lambda`$ to the variables above. The momenta are unchanged and the action acquires the positive factor $`1/\lambda`$. This is a translated and rescaled family.

There is also an on-shell robustness statement for **shape** changes, for example $`V_\varepsilon=\cosh(2\phi)+\varepsilon\cosh(4\phi)`$. Write $`U=a^2V_\varepsilon=x+\varepsilon(x^2+y^2)/\sqrt{x^2-y^2}`$ on the continued sheet. For the cap use $`P=i\cosh(2\gamma)`$, $`Q=i\sinh(2\gamma)`$, and shoot in $`(N,\gamma)`$ at fixed $`X,Y`$. The field equations are $`(x,y)''=2N^2(U_x,-U_y)`$. Near $`\tau=0`$ substitute $`(x,y)=\tau v`$. Then

```math
(\tau^2 v')'=2N^2\tau (U_x,-U_y)(v),\qquad v(0)=2N(P,Q).
```

The right-hand-side function of $`v`$ is analytic near this non-null tangent. Integrating twice with regular data gives a local contraction on a small disk (the Lipschitz bound is $`O(|\tau|)`$), hence analytic parameter dependence. Regular ODE continuation covers the remaining compact interval. At $`\varepsilon=0`$ the shooting determinant is $`8c(cP-1)\ne0`$. The cap therefore persists, fixing one common pair $`P,Q`$ at every small $`\varepsilon`$. For the unclosed history solve $`U(x_0,y_0)=0`$ and the two final conditions in $`(x_0,y_0,N)`$. At zero perturbation the first equation fixes $`x_0=0`$ with unit derivative, and the remaining determinant has magnitude $`|2(N_u+P)|\ne0`$. The unclosed saddle persists too. Regularity and the strict action inequality follow by continuity. This last argument concerns saddle actions only. Determining thimble coefficients for a changed non-Gaussian functional integral would require additional input. The exact cosh family already disproves universal suppression with both saddles on a single specified cycle.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
