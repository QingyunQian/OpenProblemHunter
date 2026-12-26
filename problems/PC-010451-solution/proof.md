# Inverse-time creep through the slow side of a shear band

The exponent alone does not identify a thermal barrier. I derive an aging alternative, including a spatial and temporal window in the presence of a sheared band. The calculation also gives a way to distinguish this mechanism from activated creep.

## Constitutive choice

Use dimensionless planar inertialess shear with no slip and positive imposed stress $`\sigma`$, uniform by force balance. Use a fluidity $`f`$ (inverse viscosity), gradient coordinate $`x`$, and

```math
\dot\gamma=\sigma f,\qquad
 \partial_t f=D f_{xx}-f^2(1-f+f^2)+|\dot\gamma|f
              =D f_{xx}+R_\sigma(f),\qquad
 R_\sigma(f)=f^2[\sigma-C(f)],\quad C(f)=1-f+f^2.
```

Here $`D>0`$ describes structural transport. This is a choice in the aging and rejuvenation fluidity tradition. In the homogeneous limit the structural age $`1/f`$ grows at asymptotically unit rate at rest. Flow subtracts a fraction proportional to the accumulated shear rate times age. The higher powers model saturation and give a nonmonotone steady curve. No temperature-dependent activation law enters. The model treats the slow viscous strain after any fast elastic step.

On the flowing stationary branch $`(\dot\gamma,\sigma)=(f C(f),C(f))`$. The first coordinate increases strictly since $`1-2f+3f^2>0`$. Stress decreases up to $`f=1/2`$, then increases. For $`3/4<\sigma<1`$ there are a stable flowing root $`F>1/2`$, an unstable root $`b=1-F`$ and an aging attractor at zero on the positive side. The latter attracts algebraically, a fact that affects how the bands communicate.

## Creep, fluidization and coexistence

Write $`A=1-\sigma`$. For a homogeneous preparation $`0<f_i<b`$ the inverse $`z=1/f`$ satisfies

```math
\dot z=A-1/z+1/z^2,\qquad
 z=At-A^{-1}\log t+O(1).
```

Indeed $`z`$ eventually grows at least linearly, giving first $`At+O(\log t)`$ and then the displayed expansion by reinsertion. Thus $`\dot\gamma\sim\sigma/(At)`$, with strain $`(\sigma/A)\log t+O(1)`$. This requires times past the initial age divided by $`A`$, and past any delay near the unstable root. For a fixed aged preparation the time offset is observable. If the leading net decay were $`-A f^p`$ with $`p>1`$, the power would instead be $`1/(p-1)`$, keeping $`\dot\gamma=\sigma f`$. The inverse-time law comes specifically from quadratic net aging. Nonmonotonicity alone does not select it.

For a preparation $`v<1/2`$ just on the flowing side, $`\sigma=C(v)+\epsilon`$, the time to a fixed $`v<f_1<1/2`$ is

```math
T=\int_v^{f_1}\frac{df}{f^2[C(v)+\epsilon-C(f)]}
   =\frac{\log(1/\epsilon)}{v^2(1-2v)}+O(1).
```

Expand at the lower endpoint or subtract its linearized pole. This is deterministic escape past a separatrix. In a heterogeneous sample the same stress places different preparations on opposite sides. Nucleation and interface travel can then add further times.

A stationary interface connecting $`F`$ to 0 requires $`\int_0^F R_\sigma df=0`$, by multiplying the stationary equation by $`f_x`$. The integral is $`F^4(3F-5b)/60`$, giving

```math
F=5/8,\quad b=3/8,\quad \sigma_M=49/64 .
```

At that stress the decreasing connecting profile $`s`$ exists by quadrature,

```math
\frac D2(s')^2=-\int_0^s R_{\sigma_M}(q)\,dq=
 \frac{s^3(F-s)^2}{5}.
```

Both ends are at infinite distance. The slow-side tail is $`s(x)\sim6D/(A x^2)`$, obtained either by the quadrature or by balancing diffusion against quadratic aging. At other stresses a traveling front, if present, obeys $`c\int (s')^2dx=\int_0^F R_\sigma df`$ for the high-fluidity phase on the left. Its direction can therefore mask an aging signal.

## A controlled time window at a band

At $`\sigma_M`$ let a maintained band impose $`s(0)=u=.02`$ at a cut in its slow tail. Consider the aging side $`x>0`$ with $`f(x,0)=u`$ and $`f(0,t)=u`$. This is a pinned-band boundary problem. The static band supplying that value is given above. I make no assumption of spatially uniform creep in the tail.

Let $`v(t)`$ be the homogeneous solution from $`u`$. Then

```math
\max\{v(t),s(x)\}\ \le f(x,t)\le\ v(t)+s(x).
```

Both lower solutions satisfy the parabolic comparison conditions. For the upper solution, $`R_{\sigma_M}`$ is concave on $`[0,2u]`$ since $`R''=-2A+6f-12f^2<0`$. With $`R(0)=0`$, $`R(v+s)\le R(v)+R(s)`$. Thus the sum is a supersolution. This also gives an explicit relative tolerance criterion, $`s(x)/v(t)\le\epsilon`$, for the local rate to follow homogeneous aging within $`\epsilon`$.

Consequently a point remote from the band has the inverse-time regime after the age transient and while $`6Dt/x^2\ll1`$, asymptotically at large $`x,t`$. At any fixed $`x`$ the rate instead approaches the nonzero tail $`\sigma_M s(x)`$. For a measured average over $`[0,L]`$ the absolute error relative to the homogeneous **rate** is at most

```math
\frac{\sigma_M}{L}\int_0^\infty s(x)\,dx
 =\frac{\sigma_M}{L}\sqrt{5D/2}
   \int_0^u\frac{dq}{\sqrt q(F-q)} .
```

The integral is finite. The average can therefore show an earlier floor than a bulk point. A flowing band of finite width adds its own rate weighted by width fraction. Slow variation of that fraction cannot in general be ignored.

The [check](check.py) verifies the front integral and solves the transient on a domain ending at $`400`$ with zero flux at that distant edge, $`D=1`$. At times $`10^3,10^4`$ the numerical rates at $`x=10`$ are $`.009553,.009457`$, whereas at $`x=300`$ they are $`.002766,.000336`$. Halving the mesh spacing from 1 to .5 changes these rates by about $`10^{-6}`$ or less up to rounding. The limiting homogeneous value of $`t\dot\gamma`$ is $`49/15`$. The finite-domain calculation illustrates the separate windows. The comparison bound is on the half-line.

## Distinguishing an activated regime

In an alternative locally activated model let $`\dot\gamma=\nu e^{-B(\gamma,\sigma)/T}`$ with Boltzmann constant absorbed into $`T`$. If the transient barrier rises approximately linearly over the probed strain interval, $`B=B_i+b_\gamma(\gamma-\gamma_i)`$ with $`b_\gamma>0`$, then integration gives

```math
\dot\gamma=\frac{T/b_\gamma}{t+T e^{B_i/T}/(b_\gamma\nu)} .
```

This gives the **same exponent** as the nonactivated example. For fluidization through a barrier maximum the passage time is $`\int e^{B/T}d\gamma/\nu`$. It has leading log $`B_{\max}(\sigma)/T`$ in a large-barrier regime with a regular prefactor. Exponential stress dependence follows over a range with approximately affine decreasing $`B_{\max}`$, provided a positive-rate branch is reached and propagation, structural evolution independent of strain and slip are subleading. The monotone local constitutive and homogeneous assumptions used for simple yield-stress flow must be checked on that branch. A measured global nonmonotone curve supplies no such guarantee.

These mechanisms can be separated experimentally by measuring local rates versus distance from an arrested interface, the aging offset after varied waiting times, and the temperature and stress dependence of the prefactor and passage time. The structural model predicts the $`x^2/D`$ cutoff, stress-dependent coefficient $`\sigma/(1-\sigma)`$ and logarithmic separatrix delay together. The reported $`1/t`$ alone in kaolin or ketchup cannot select one of the two mechanisms. This is a constitutive derivation and identifiability result, without a microscopic assignment to either specimen.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
