# A certified interval of width 0.0058 for the phonon entropy stability exponents

For the exact state, full temperature band and entropy window in [PC-90821](https://github.com/OpenRSI-Foundation/physics-commons/issues/4414), I obtain


```math
\boxed{\quad 0.1027<\theta_-\le\theta_+<0.1085.\quad}
```


This meets the stated interval criterion. It does not assert equality of the exponents. The substantial new bound is on $`\theta_+`, via **positive measures** giving exponentially small data discrepancies. For $`\theta_-` I give a self-contained certificate slightly weaker than the numerical value 0.1028 in the [proposal materials](https://github.com/wjw12/openrsi-phonon-dos-heat-envelope/tree/9b7f569df7f112cc01b828bcd450f3990c5177cb). No floating-point harmonic measure or finite-error extrapolation is assumed.

All temperatures and frequencies are in the Kelvin convention of the question. The symbol $`C` in estimates denotes a positive constant independent of the perturbation order and error, and may change between estimates.

## 1. Folding a real disk interval

Define $`p_D(T)=(\sqrt{1+(2\pi T/D)^2}+2\pi T/D)^{-1}`. For $`0\le a<b<1`, set


```math
r=\frac{b-a}{1-ab},\qquad d=\frac{r}{1+\sqrt{1-r^2}},\qquad c=\frac{a+d}{1+ad},\qquad B_{a,b}(z)=\left(\frac{z-c}{1-cz}\right)^2.
```


The unsquared automorphism sends $`a,b` to $`-d,d` by substitution. Thus the full inverse image of $`[0,d^2]` in the disk is exactly $`[a,b]`. The map is proper, carries the unit circle to itself and is strictly increasing to the right of $`b` on the real diameter. Apply this operation repeatedly, replacing the interval each time by $`[0,d^2]`. Write $`B` for the resulting composition and $`[0,s]` for the final interval. All the stated inverse-image and monotonicity properties persist.

## 2. Lower exponent by analytic continuation

Use any two admissible states, measure difference $`\nu` and electronic coefficient difference $`\delta` in common units. The function


```math
g(\beta)=\beta H(\beta)+\delta,\qquad H(\beta)=3R\int K(\beta\omega)\,d\nu(\omega)
```


is analytic in the plane cut along $`\pm i[2\pi/360,\infty)`. Indeed the kernel has only the nonzero poles $`2\pi i n`, and is uniformly bounded on the relevant compact sets. The measure difference has total variation at most two and $`\delta` is uniformly bounded for $`\epsilon\le1` by the data at 12 K and nonnegativity. On the measured inverse temperatures $`|g|\le C\epsilon`.

Use $`\beta=2q z/(1-z^2)` with $`q=2\pi/360` on the unit disk. The real part of this expression can vanish inside only on the imaginary diameter, where $`|\beta|<q`. Thus the composition $`G(z)=g(\beta(z))` is analytic and uniformly bounded on every fixed compact subdisk. Positive inverse temperature $`1/T` corresponds to $`z=p_{360}(T)`, and $`G(0)=\delta`.

Take three folds starting at $`[a,b]=[p_{360}(30),p_{360}(12)]`. Write $`\sigma` for the arcsine probability measure on the resulting $`[0,s]`, the image of uniform angle on $`[0,\pi]` under $`s(1+\cos u)/2`. Define


```math
v(z)=\frac{1}{\log(s/4)}\int\log\left|\frac{B(z)-y}{1-yB(z)}\right|\,d\sigma(y).
```


This function is harmonic on the disk off $`[a,b]`, vanishes continuously on the circle, and extends continuously to the slit with $`v\le1`. In fact at a slit value $`w=B(z)` the numerator potential $`\int\log|w-y|\,d\sigma(y)` equals $`\log(s/4)`. To see this put $`w=s(1+\cos u_0)/2`, factor the cosine difference into the two circle distances $`|e^{iu}-e^{\pm iu_0}|` times $`1/2`, and average over the full circle. Each log distance averages to zero by the elementary log-sine integral. Continuity follows also by splitting off an interval of radius $`\eta` around a possible singularity, whose contribution is uniformly $`O(\sqrt\eta(1+|\log\eta|))` by the arcsine mass bound. The denominator $`1-yw\le1` on the slit increases the integral before division by the negative logarithm.

For a circle of radius $`\rho<1` enclosing all the evaluation points and the slit, let $`m_\rho=\max_{|z|=\rho}v(z)`. Choose $`C_\rho` to bound both $`|G|` on that circle and $`|G|/\epsilon` on the slit. The subharmonic maximum principle applied to $`\log(|G|/C_\rho)-(v-m_\rho)\log\epsilon` gives


```math
|G(z)|\le C_\rho\,\epsilon^{v(z)-m_\rho},\qquad m_\rho\longrightarrow0.
```


For $`z=0` or $`b\le z\le p_{360}(2)` the image $`w=B(z)` is between $`s` and $`Y=\max(B(0),B(p_{360}(2)))`. Thus $`v(z)\ge\log(Y/(1-sY))/\log(s/4)`. The certificate below gives $`Y/(1-sY)<0.15862`, $`s/4>1.649\cdot10^{-8}` and


```math
0.15862^{10000}<(1.649\cdot 10^{-8})^{1027}.
```


Consequently the lower bound on $`v` is strictly greater than $`0.1027`. Fix $`\rho` close enough to one to retain a strict margin. This bounds both $`\delta` and $`g(1/T)` with a common exponent greater than $`0.1027` on $`2\le T\le12`. The measured band handles $`12\le T\le20` directly for $`g`. Integrating $`H(1/T)=T(g(1/T)-\delta)` with $`dT/T` gives the asserted lower bound on $`\theta_-`, uniformly over all pairs.

## 3. A perturbation inside the true Debye component

Now use $`D=300`, $`x=(\omega/D)^2` and $`z_T=(2\pi T/D)^2`. The continuous part of the true measure on $`0<x<1` has density $`(0.85)(3/2)\sqrt x`. The atom stays fixed. Take **nine** folds starting at $`[0,p_D(12)^2]`. Reuse $`B` for this new composition and denote its final endpoint by $`A`. Put $`X=B(p_D(2)^2)`. In particular $`0<A<X<1`. The certificate verifies $`X^{2000}>A^{217}`.

Define on the complement of $`[-1,0]`


```math
u(z)=(\sqrt{1+z}-\sqrt z)^2,\qquad
F_m(z)=u(z)(1-u(z))^4 B(u(z))^m,\qquad m=1,2,\ldots.
```


Here $`u` is the inverse branch of $`z=(1-u)^2/(4u)` tending to zero at infinity. The two roots are reciprocal, and unit roots occur precisely on the cut, so this branch maps into the unit disk. We have $`u(z_T)=p_D(T)^2`. Along the upper lip at $`-x` one has $`|u|=1` and $`|1-u|=2\sqrt{x}`.

Set


```math
\rho_m(x)=-\frac{\operatorname{Im} F_m(-x+i0)}{\pi x},\qquad
F_m(z)=\int_0^1\frac{x}{x+z}\rho_m(x)\,dx.
```


The second identity follows by taking the Cauchy contour around the cut. The two lips are conjugates, the endpoints are bounded and $`F_m` decays at infinity. The sign follows from the upper-lip imaginary part of a Stieltjes transform. Moreover $`|\rho_m(x)|\le16x/\pi` uniformly in $`m`. Letting $`z\downarrow0` gives $`\int\rho_m=F_m(0+)=0`. Therefore adding and subtracting $`\rho_m(x)\,dx/10` to the true measure in this coordinate gives two nonnegative unit measures. Indeed $`16x/(10\pi)<(0.85)(3/2)\sqrt{x}` for $`0<x\le1`. Push back by $`\omega=D\sqrt{x}`, preserving the original atom, and use the true electronic coefficient in both states. These perturbations require no mass between 300 and 360 K.

## 4. From the Stieltjes transform to the actual measurements

Write $`f_m(T)=F_m(z_T)`. The normalized heat response to the signed perturbation before its factor $`\pm1/10` is


```math
L_m(T)=\int_0^1 K(D\sqrt{x}/T)\rho_m(x)\,dx
=2\sum_{n\ge1}\left[f_m(nT)+T\frac{d}{dT}f_m(nT)\right].
```


Indeed the [partial fractions for the hyperbolic cotangent](https://dlmf.nist.gov/4.36) give


```math
\frac{y}{2}\coth\frac{y}{2}=1+2\sum_{n\ge1}\frac{y^2}{y^2+4\pi^2 n^2}.
```


Applying $`1-y\,d/dy=1+T\,d/dT` at $`y=D\sqrt x/T` gives $`K(y)`, and the constant integrates to zero. The series and these differentiated terms are uniformly summable on compact positive temperature intervals by comparison with $`\sum n^{-2}`.

For $`t\ge12`, $`0\le B(p_D(t)^2)\le A`. The derivative of $`B` is bounded on this fixed interval of arguments. Moreover $`p_D(t)^2=O(t^{-2})` and $`|t(d/dt)p_D(t)^2|\le2p_D(t)^2`. Differentiating gives


```math
|f_m(t)|+|t f'_m(t)|\le C(m+1)t^{-2} A^m,
```


where the fixed factor $`A^{-1}` from differentiation enters $`C`. Every harmonic $`nT` obeys this for $`12\le T\le30`. Since the true heat data have a positive minimum, both states meet the relative band at $`\epsilon_m=C_1(m+1)A^m` for an $`m`-independent $`C_1`.

## 5. Why the entropy discrepancy survives

Direct integration of the response gives


```math
\frac12\int_2^{20}L_m(T)\frac{dT}{T}
=\sum_{n\ge1}\left[\int_2^{20} f_m(nT)\frac{dT}{T}+f_m(20n)-f_m(2n)\right].
```


At $`t=2` the value $`f_m(2)=c_0X^m` has $`c_0=p_D(2)^2(1-p_D(2)^2)^4>0`. For **every** $`t>2`, $`B(p_D(t)^2)<X` by strict monotonicity above the fold interval and the bound $`A` inside it. Also $`0\le f_m(nT)/X^m\le C n^{-2}` for $`T\ge2`. Dominated convergence shows that after division by $`X^m` all integrals and all endpoint terms except $`-f_m(2)` vanish in the limit. This endpoint is essential because it prevents cancellation at the exponential scale.

Restoring the fixed factors $`3R` and the difference of the two perturbation amplitudes gives $`W(\epsilon_m)\ge c_1 X^m` eventually, with $`c_1>0`. For $`\epsilon_{m+1}\le\epsilon\le\epsilon_m` monotonicity gives $`W(\epsilon)\ge c_1 X^{m+1}`. Since $`\log\epsilon_m=m\log A+O(\log m)`, it follows for the **limsup over all errors** that


```math
\theta_+\le\frac{\log X}{\log A}<\frac{217}{2000}=0.1085.
```


## 6. Arithmetic certificate

Run `python3 -IB check.py`. It uses integer endpoints at scale $`10^{460}`, outward rounding, integer square roots and the alternating series in Machin's identity $`\pi=16\arctan(1/5)-4\arctan(1/239)`. All threshold comparisons use rational integer powers. In the upper test, reducing each bound to nine leading digits before taking powers is also outward. Printed leading digits are diagnostics. The inequalities checked by assertions supply the certificate. The folded intervals have left endpoint zero and positive right endpoint at each step. No kernel discretization enters either proof.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
