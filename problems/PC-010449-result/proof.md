# Activity softening versus the reset overshoot in a self-generated stress diffusion

Existence of a decreasing small-rate stationary flow curve, including a finite negative right derivative.

With unit yielding rate and reset to zero, take $`D=\alpha\Gamma`$ and a threshold $`h=1-c\sqrt D`$ near zero. At $`\alpha=\tanh(3)/6`$ the leading square-root coefficient changes sign exactly at $`c=1`$. An activity-only threshold also realizes any prescribed finite negative initial slope.

## Stationary closure

Between events let the local stress follow drift $`v>0`$ and variance rate $`2D`$. Outside $`[-h,h]`$ reset to zero at rate one. Denote the stationary event frequency by $`\Gamma`$ and the event stress before reset by $`Y`$. There is no imposed noise. Extend all positive threshold laws below arbitrarily away from zero, e.g. by freezing them at a small cutoff.

First fix $`D,h>0`$. The process regenerates with finite mean cycle time. From any starting point there is a uniform positive chance of resetting within a fixed time, by requiring Brownian motion to drive far enough toward the nearer exterior and stay outside for one unit, with a rate-one clock ring there. Iteration gives a geometric tail. The normalized cycle occupation measure is invariant and the event law is its restriction to the exterior divided by $`\Gamma`$. Solving $`Dp''-vp'-p=0`$ on each exterior gives

```math
Y=\begin{cases}h+\ell_+ U &\text{with probability }p,\\-h-\ell_- U&\text{otherwise},\end{cases}\qquad
\ell_\pm=(\sqrt{v^2+4D}\pm v)/2,
```

where $`U`$ is unit exponential. Put $`a=D/v`$. Applying stationarity to $`e^{-x/a},x,x^2`$ gives

```math
p\frac{e^{-h/a}}{1+\ell_+/a}+(1-p)\frac{e^{h/a}}{1-\ell_-/a}=1,\quad \Gamma E Y=v,\quad 2v\bar x+2D=\Gamma E Y^2.
```

Cutoffs are removable by the exponential tails ($`\ell_-<a`$). Thus the first equation fixes $`p`$ and the only closure and stress equations needed are

```math
a E Y=\alpha,\qquad \bar x=a(E Y^2/(2\alpha)-1).
```


## Threshold test

Set $`t=\sqrt v`$ and $`D=at^2`$. For fixed $`a,h`$ positive the formulas extend analytically to $`t=0`$ using $`\ell_\pm=t\sqrt{a+t^2/4}\pm t^2/2`$. Through first order both moments are those of a binary event at $`\pm H`$, $`H=h+t\sqrt a`$, with weights fixed by the exponential identity there. This follows by expanding each exponential average and polynomial moment, since the overshoot variance is second order and the two weight coefficients stay separated. Hence

```math
a E Y=aH\tanh(H/(2a))+O(t^2),\qquad E Y^2=H^2+O(t^2).
```

At $`H=1`$ the limiting equation has root $`a_0=1/6`$ for the stated $`\alpha`$. Write $`a(H)`$ for its continuation. The log derivative of the left side in $`a`$ is $`1-r`$ with $`r=2z/\sinh(2z)<1`$, $`z=H/(2a)`$. The analytic implicit function theorem applies also to the exact equations with $`h=1-c\sqrt D`$. For $`S(H)=a(H)(H^2/(2\alpha)-1)`$,

```math
S'(H)=\frac{a(H)}{2\alpha H(1-r)}\big[(1-3r)H^2+2\alpha(1+r)\big].
```

At $`z=3`$ this is positive since $`\sinh 6>18`$. Therefore

```math
\bar x=S(1)+(1-c)\sqrt{a_0} S'(1)\sqrt v+O(v).
```

Analyticity in $`t`$ justifies differentiating. In particular the same model with constant threshold strengthens at small rate.

## If slope means a finite derivative

Use $`s=\sqrt D`$ as the parameter and substitute $`v=s^2/a`$. Define $`a(s),h(s)`$ locally by the two exact equations

```math
a E Y=\alpha,\qquad a(E Y^2/(2\alpha)-1)=S(1)-b s^2/a
```

for any chosen $`b>0`$. This specifies a constitutive threshold as a function of activity alone via $`s=\sqrt{\alpha\Gamma}`$. Its Jacobian determinant in $`(a,h)`$ at zero is the positive first-equation derivative in $`a`$ times $`S'(1)`$ by elimination. Thus a unique analytic law exists there and $`h(s)=1-s+O(s^2)`$ by the same effective-threshold expansion. Since $`v=s^2/a(s)`$ increases locally, this realizes exactly $`\bar x=S(1)-bv`$ for small positive rates.

## Context and sources

Wortel, Dauchot and van Hecke motivate the kinetic question. The granular friction and particle studies cited on the card concern other mechanisms or models. Here the additional ingredient and the competing positive correction are derived within a reset diffusion.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10449) · [arXiv 1603.04828](https://arxiv.org/abs/1603.04828) · [arXiv 1704.00740](https://arxiv.org/abs/1704.00740) · [arXiv 2407.15436](https://arxiv.org/abs/2407.15436)
