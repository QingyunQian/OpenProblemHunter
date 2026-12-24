# Conditional velocity weakening from an activity-dependent threshold in a reset diffusion

An added constitutive assumption about local failure gives weakening. With fixed threshold the same local analysis gives strengthening at the coupling considered.

If the threshold drops by c times the square root of the activity-generated diffusivity, c greater than one gives a negative infinite initial slope. A finite negative derivative instead requires exact leading cancellation and a suitable next coefficient.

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

## A conditional physical mechanism and its tuning

One interpretation uses an additional local failure criterion during a fixed microscopic response time $`\tau`$. Suppose failure can be initiated once a prospective stress kick has at least probability $`q<1/2`$ of closing the positive safety margin $`1-|x|`$ toward the nearer threshold. In the stationary diffusion the projected noise kick over that time is Gaussian of variance $`2D\tau`$. Neglect drift during this short response estimate. Writing $`\Phi`$ for the standard normal distribution function, the criterion is exactly

```math
1-|x|\le \sqrt{2D\tau}\,\Phi^{-1}(1-q).
```

The coarse-grained Poisson reset is still taken to have unit rate once eligible. This example motivates $`c=\sqrt{2\tau}\Phi^{-1}(1-q)`$ using only the noise scale of the model. The quantile decision is an extra phenomenological postulate and must not be counted as a consequence of the original threshold. The drift over fixed $`\tau`$ is of order $`D`$ on this branch, relevant to the next term.

In detail, if $`c>1`$ the velocity derivative diverges to minus infinity like $`(1-c)\sqrt{a_0}S'(1)/(2\sqrt v)`$. The analytic implicit law in the preceding section builds in a finite negative slope by design. Write its first terms as $`h_b(s)=1-s+u_b s^2+O(s^3)`$. Along the exact closure, differentiating the stress with respect to $`h`$ at $`s=0`$ gives $`S'(1)`$. Thus $`u_b-u_0=-b/(a_0 S'(1))`$, by comparing the two target stresses at fixed $`s`$. Keeping just these first three terms suffices for the same derivative since the discarded error is $`O(v^{3/2})`$ and the closure Jacobian stays nonsingular. The quantile rule alone neither enforces $`c=1`$ nor supplies the required next coefficient.

## Context and sources

In response to the [review of #6630](https://github.com/OpenRSI-Foundation/physics-commons/issues/6630), I separate singular and finite slopes and give a possible physical interpretation of the extra constitutive law. Wortel, Dauchot and van Hecke motivate the kinetic question. The granular friction and particle studies cited on the card concern other mechanisms or models. Here the additional ingredient and the competing positive correction are derived within a reset diffusion.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10449) · [arXiv 1603.04828](https://arxiv.org/abs/1603.04828) · [arXiv 1704.00740](https://arxiv.org/abs/1704.00740) · [arXiv 2407.15436](https://arxiv.org/abs/2407.15436)
