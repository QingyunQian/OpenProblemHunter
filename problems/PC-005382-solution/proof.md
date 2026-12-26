# The CMC branch at a shrinking pair of anchors

Take $`d`$ and $`K`$ fixed. Use the trace of the second fundamental form with future unit normal and sign $`K=\operatorname{div}n`$, so $`K>2\sqrt{d-1}`$ on the positive-time branch. Reverse the sign label if the other convention is used. Let $`R=1-\epsilon`$, $`q=\sqrt{1-R^2}`$ and $`z=q\cosh T`$. The result, uniform as $`T\to+\infty`$ and $`z\to0`$, is


```math
C=\frac{2\Omega_{d-1}}{G_N}\,q\cosh T\,[1+O_{d,K}(z^2)],\qquad
\partial_T\log C=\tanh T+O_{d,K}(z^2).
```


This includes the window in the question since $`\cosh T_{\max}=1/q`$. It is a moving-cutoff asymptotic for the volume evaluated on the CMC slice. No derivative of the spacetime-volume term used to select the slice enters $`C`$.

## Regular coordinates and local expansion

Write the global metric, measured from the equator, as


```math
ds^2=\sec^2 u\,(-du^2+dx^2+\cos^2 x\,d\Omega_{d-1}^2),\quad
r=\cos x/\cos u.
```


The anchors are $`(u,x)=(b,\pm a)`$ with


```math
\tan b=q\sinh T,\qquad \tan a=q\cosh T/R.
```


Indeed the embedding time is $`\tan u`$ and the axial embedding coordinate is $`\sec u\sin x`$. They equal $`q\sinh T`$ and $`\pm q\cosh T`$ there. For the even graph $`u(x)`$ the trace condition is


```math
u''=(1-u'^2)\big[K\sec u\sqrt{1-u'^2}-d\tan u+(d-1)u'\tan x\big].
```


This follows by taking the divergence of $`\cos u\,(\partial_u+u'\partial_x)/\sqrt{1-u'^2}`$. Shoot from $`u(0)=p,\ u'(0)=0`$. The endpoint map $`u(a;p)`$ is analytic near $`(a,p)=(0,0)`$ with $`p`$-derivative 1 there. Solve $`u(a;p)=b`$ analytically. For $`0\le b\le a\ll1`$ and $`0\le t\le1`$,


```math
u(at)=b+\tfrac12 K a^2(t^2-1)+O(a^3),\qquad
u'(at)=Kat+O(a^2).
```


These follow directly from $`u''(0)=K\sec p-d\tan p`$. In particular the CMC bow is of second order in the anchor separation. Evaluating the induced volume gives


```math
\begin{aligned}
\frac{G_N C}{2\Omega_{d-1}a}
&=\int_0^1 \sec^d u(at)\,\cos^{d-1}(at)\sqrt{1-u'(at)^2}\,dt\\
&=1+\frac d2 b^2-\frac{d-1+K^2}{6}a^2+O_{d,K}(a^3).
\end{aligned}
```


The remainder is analytic in $`(a,b)`$ and has total order at least three. At fixed cutoff, $`a_T,b_T=O(a)`$, so differentiation preserves that order. Since $`a=z[1+O(z^2)]`$ and $`a_T/a=\tanh T+O(z^2)`$, the two stated estimates follow. In particular the first effect of $`K`$ in the normalized volume is quadratic in $`a`$.

## Identifying the sheet

A local solution would not by itself identify the branch reaching late positive time. We verify the continuation. In the window $`p=b+O(a^2)>0`$. Let $`s_f`$ be the smaller positive root of


```math
K=\mu(s_f),\qquad \mu(s)=s^{-1}+(d-1)s.
```


It lies in $`(0,1/\sqrt{d-1})`$. Continue $`p`$ in $`(0,p_f)`$, with $`p_f=\arcsin s_f`$. The central radius is $`r_t=\sec p`$. Along the right half, using proper length $`\ell`$, the angular principal curvature is $`w=n(r)/r`$. At the center $`w=\sin p`$. The remaining curvature is $`K-(d-1)w`$. The Codazzi equation in a space form gives $`\dot w=(\dot r/r)(K-dw)`$, where dots denote $`\ell`$-derivatives. This follows by differentiating an angular unit tangent along a meridian, whose transverse expansion is $`\dot r/r`$. Also $`\nabla r\cdot\nabla r=1-r^2`$. Thus


```math
w=K/d+(\sin p-K/d)(r_t/r)^d,\qquad
\dot r^2=1-r^2+r^2w^2 .
```


The central radius bends down because $`r''(0)/r_t=\sin p\,(K-\mu(\sin p))<0`$ for the graph derivative. There is no second zero before reaching $`R`$. Indeed for $`1<r<r_t`$, at any contact of $`w`$ with $`s=\sqrt{1-r^{-2}}`$ we have $`r(w-s)'_r=K-\mu(s)<0`$. Hence $`w>s`$ throughout by the sign at the first contact $`r_t`$. At $`r=1`$ strict positivity follows also from the square-root behavior of $`s`$ and smoothness of $`w`$. For $`r<1`$ the radial square is strictly positive.

This decreasing solution reaches $`R`$ at finite length for each such $`p`$. The initial radial zero is simple and the static horizon is regular in a null chart. More explicitly, in retarded static null time $`v=t-\int dr/(1-r^2)`$ the unit tangent has $`\dot v=-(rw+\dot r)/(1-r^2)`$ on the right, finite at the horizon by cancellation. This follows by orthogonality to the future normal with $`n(r)=rw`$ and by the positive outward spatial orientation in the static patch. It gives a finite coordinate variation away from the central turning point as well. Reflection gives the left half.

There is no fold in the anchor time. The normal lapse $`N`$ for variation of $`p`$, positive at the center with $`\dot N(0)=0`$, obeys


```math
(r^{d-1}\dot N)^{\displaystyle\cdot}=r^{d-1}(|A|^2-d)N,\qquad
|A|^2=K^2/d+d(d-1)(w-K/d)^2 .
```


Here $`A`$ is the second fundamental form. This is the CMC variation equation $`\delta K=\Delta N-(|A|^2+\mathrm{Ric}(n,n))N=0`$, obtained in Gaussian normal coordinates by the parallel-slice Riccati equation and the graph Hessian term. Since $`\sin p<s_f<K/d`$, $`|A|^2`$ is smallest at the center, where it strictly exceeds the limiting central value $`K^2/d+d(d-1)(s_f-K/d)^2=1/s_f^2+(d-1)s_f^2\ge d`$ since $`s_f<1/\sqrt{d-1}`$. Integration gives $`N>0`$. Reparametrizing to the endpoint of fixed radius does not change the normal component, so the timelike future-directed static clock increases strictly with $`p`$.

At $`p_f`$ the graph through the center is exactly the constant-radius cylinder $`r=\sec p_f`$, equivalently $`\cos u=\cos p_f\cos x`$, with trace $`\mu(s_f)`$. On every compact interval $`0\le x\le x_0<\pi/2`$ the cylinder stays spacelike and regular. Continuous dependence forces the first cutoff intersection of the nearby graphs to move beyond $`x_0`$ as $`p\uparrow p_f`$. Hence $`a\to\pi/2`$, or $`T\to+\infty`$. This identifies the local branch with the late-time branch of [Complexity = Anything](https://arxiv.org/abs/2305.11280). Its eventual linear behavior at fixed cutoff is compatible with the precritical unit exponential slope obtained here.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
