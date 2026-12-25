# Explicit one-sided intensity asymptotics for the complex impurity

This supplements the [phase and Fourier representation](proof.md). In particular it quantifies the divergence in the attractive regime. Write

```math
a=\Re\delta>-\tfrac12,\quad b=\Im\delta,\quad c=\beta/4>0,\quad
k=2c,\quad r=2a,\quad m=1+r+2c,
\qquad C=\frac{|\Gamma(1+\delta)|^2}{2\pi\Gamma(1+2a)}.
```


**Theorem.** For $`\sigma\in\{-1,1\}`$ define

```math
K_\sigma=C e^{-\sigma\pi b}\, k^r\frac{\Gamma(1+k)}{\Gamma(1+r+k)} .
```

As $`x\downarrow0`$, for the full parameter range,

```math
\rho_{\beta,\delta}(\sigma x)\sim K_\sigma x^r .                 \tag{1}
```

Moreover, whenever $`a+k>0`$,

```math
\frac{\rho_{\beta,\delta}(\sigma x)}{K_\sigma x^r}
 =1+\sigma\,\frac{kb}{a+k}x+o(x).                                \tag{2}
```

The direction of the jump in the weight fixes both signs. For instance the right-to-left ratio tends to $`e^{-2\pi b}`$. I do not assume differentiability of the reduced intensity when $`a+k\le0`$.

The gamma factor is suggested by a finite circular Jacobi calculation, given in Section 5. The issue is to justify the behavior **after** the infinite-size limit. I do this using the limiting phase directly. The estimates include trajectories which travel back to a neighborhood of a singular point after leaving the initial arc.

## 1. Comparison near the entrance

By reflection it suffices to take spectral parameter $`\lambda>0`$. Use the phase $`X_t=\alpha_\lambda(t)`$ of the main proof, with $`s_t=\lambda e^{ct}`$ and $`t\le0`$. Write its noise as $`2\sin(X_t/2)\,dW_t`$ by rotating the two Brownian increments using the unit vector $`(-\sin(X_t/2),\cos(X_t/2))`$. These are standard Brownian increments on every finite interval. Thus

```math
dX=(c s_t-a\sin X-b(1-\cos X))dt+2\sin(X/2)dW .
```

In a small right neighborhood of zero put $`U=4\tan(X/4)`$. This makes the diffusion coefficient exactly $`U`$. The drift is $`c s_t-aU+D(s_t,U)`$, where

```math
D(s,u)=cs\,u^2/16+
 \frac{(2a+1)u^3/16-bu^2/2}{1+u^2/16}.
```

This follows from Itô's formula, using $`U'=1+U^2/16`$. With $`R_t=U_t/s_t`$ the equation reads

```math
dR=\{c-(a+c)R+\Delta(s_t,R)\}dt+R\,dW,\qquad
\Delta(s,y)=D(s,sy)/s.                                           \tag{3}
```

From now on smoothly cut off $`D`$ in $`u`$ at a small distance from zero, leaving it unchanged for $`0\le u\le\eta`$ and zero for $`u\ge2\eta`$. For $`0<s\le\lambda\le1`$, by decreasing $`\eta`$ one can arrange for any prescribed small $`\epsilon>0`$ that

```math
|\Delta(s,y)|\le \epsilon y,\quad
|\partial_y\Delta(s,y)|\le\epsilon,\quad
|\Delta(s,y)|\le K s y^2,\quad
\Delta(s,y)/s\longrightarrow -b y^2/2
```

for $`y\ge0`$, with the limit locally uniform as $`s\to0`$. Constants may depend on the fixed parameters and cutoff.

For a real shift $`v`$ with $`m+2v>0`$ define the stationary process

```math
Y_v(t)=c\int_{-\infty}^t
 \exp\{W_t-W_u-(a+c+v+1/2)(t-u)\}\,du .
```

It solves (3) with $`\Delta=-vR`$. Write $`Y=Y_0`$, $`L=Y_\epsilon`$, $`V=Y_{-\epsilon}`$. Comparison gives a positive solution $`R=R^\lambda`$ of (3) satisfying $`L\le R\le V`$. Indeed start at zero at time $`-n`$ and let $`n`$ grow. The solutions increase by scalar comparison and lie below $`V`$. Convergence on each fixed finite interval follows from convergence of the left endpoint and continuous dependence. Here division by the geometric Brownian factor reduces the equations to ordinary differential equations with pathwise Lipschitz coefficients on compact time intervals.

These stationary laws are inverse gamma with scale $`2c`$ and shape $`m+2v`$. One verification is to solve the stationary equation on $`(0,\infty)`$. For the density $`\pi_v`$ the zero-current equation is

```math
(y^2\pi_v)'=2(c-(a+c+v)y)\pi_v,\qquad
\pi_v(y)=\frac{(2c)^{m+2v}e^{-2c/y}}{\Gamma(m+2v)y^{m+2v+1}} .
```

The stationary law given by the integral has a density by interior ellipticity. Any nonzero constant current adds a nonintegrable $`1/y`$ term at infinity by the integrating factor formula. The zero current also gives reversibility: the generator is $`(2\pi_v)^{-1}\partial_y(y^2\pi_v\partial_y)`$, symmetric first for the processes killed on compact subintervals and then in the exhaustion limit by the explicit positive nonexplosive solution.

Let $`M_j=\mathbb E Y(0)^j=(2c)^j\Gamma(m-j)/\Gamma(m)`$ for $`j<m`$. In particular

```math
M_r=M_{r+1}=k^r\Gamma(1+k)/\Gamma(1+r+k).                         \tag{4}
```

Unit-interval suprema of $`Y_v`$ have finite positive moments of every order below $`m+2v`$. This follows by starting at the left endpoint in the linear solution and using the exponential moments of the Brownian oscillation on a unit interval. In particular their growth into the past is almost surely subexponential.

Up to the first time $`\tau`$ at which $`X=4\arctan(\eta/4)`$, the actual phase satisfies $`4\tan(X_t/4)=s_t R_t`$. To check the entrance matching, compare the two transformed equations from $`-n`$ on their common uncut interval. The difference of the scaled variables is bounded at fixed $`t`$ by the initial difference times

```math
\exp\{W_t-W_{-n}-(a+c+1/2-\epsilon)(t+n)\}.
```

The initial scaled phase is $`O_\lambda(e^{cn})`$ almost surely by the entrance condition. Choose $`\epsilon<a+1/2`$. This sends the difference to zero, first at rational times and then by continuity up to the first exit of either path. The exit times agree. Set $`\tau=\infty`$ if no exit occurs by time zero.

For $`0<q<m-2\epsilon`$, summing the unit-interval supremum bound on $`V`$ over past intervals gives

```math
\mathbb P(\tau\le t)\le K_q(\lambda e^{ct})^q,\qquad t\le0 .       \tag{5}
```

Here and below all estimates of entrance laws can use the same $`W`$ for the cut-off solutions for different $`\lambda`$, since their construction is a functional of its increments.

## 2. The linear perturbation on the continued process

Set

```math
J(u,t)=\exp\{W_t-W_u-(a+c+1/2)(t-u)\},\qquad
Z=\int_{-\infty}^0 e^{cu}V(u)\,du .
```

Almost surely $`Z<\infty`$. The extra per capita drift in (3) has absolute value at most $`K\lambda e^{ct}V(t)`$. Variation of constants with this term included in the exponential gives

```math
|\log(R_0^\lambda/Y(0))|\le K\lambda Z.
```

Indeed the factor comparing each positive integrand with the unperturbed one lies between $`e^{-K\lambda Z}`$ and $`e^{K\lambda Z}`$. The initial terms disappear by the past growth bound. The same reasoning gives convergence to $`Y`$ at each earlier time. Treating the perturbation instead as an additive term yields

```math
\frac{R^\lambda_0-Y(0)}{\lambda}\longrightarrow
 -\frac b2\int_{-\infty}^0 J(u,0)e^{cu}Y(u)^2\,du .                 \tag{6}
```

Dominated convergence here is pathwise, using the same integrand with $`V^2`$ and a constant in place of $`-b/2`$, which is integrable by subexponential growth.

For the leading moment, comparison alone gives $`\mathbb E(R^\lambda_0)^r\to M_r`$ by dominated convergence. For its derivative suppose $`a+2c>0`$. Choose $`\epsilon`$ small throughout, in particular with $`m-2\epsilon>r+1`$. By the logarithmic bound, a majorant for the absolute difference quotient of the $`r`$-th powers is

```math
K|r| Z\max\{V(0)^r,L(0)^r\}.
```

For $`r\ge0`$ this is integrable by Hölder with moment $`r+1`$. Here is the extra argument for $`r<0`$ when even the stationary mean can diverge.

Choose $`h>1`$ close to one and $`\epsilon>0`$ small enough for

```math
h(r+1)<m-2\epsilon,\qquad
 \max(0,(h-1)/2-a-c+\epsilon)<d<c .
```

For the conjugate exponent $`h'`$, $`(V(0)/L(0))^{|r|h'}`$ has finite mean after possibly further reducing $`\epsilon`$. Indeed the integral defining $`Y_v`$ is log-convex in $`v`$. Interpolate $`-\epsilon`$ between $`\epsilon`$ and a fixed $`-\epsilon_0`$ with $`0<2\epsilon_0<m`$. This bounds $`V/L`$ by $`(Y_{-\epsilon_0}/L)^{2\epsilon/(\epsilon_0+\epsilon)}`$ at time zero. Apply Cauchy–Schwarz and use the negative moments of $`L`$.

Now

```math
\mathbb E[V(-t)L(0)^r]\le K
\big(\mathbb E[V(-t)^h V(0)^{rh}]\big)^{1/h}
\le K' e^{dt}\qquad(t\ge0).
```

For the second inequality use reversibility of $`V`$ and
$`\mathbb E_y V(t)^h\le K e^{hdt}(1+y^h)`$. The latter follows by applying the generator to $`y^h`$, bounding its $`h c y^{h-1}`$ term by a constant plus a sufficiently small multiple of $`y^h`$. The required stationary moments are $`rh`$ and $`(r+1)h`$. Integration against $`e^{-ct}`$ proves the majorant claim.

Let $`P_t`$ be the transition semigroup of $`Y`$ and $`f(y)=y^r`$. Differentiating the linear solution in its starting point gives

```math
\lim_{\lambda\downarrow0}
 \frac{\mathbb E(R^\lambda_0)^r-M_r}{\lambda}
 =-\frac b2\int_0^\infty e^{-ct}
 \int_0^\infty y^2(P_t f)'(y)\pi_0(y)\,dy\,dt .
```

For fixed $`t`$ the solution is affine in $`y`$ with a positive random multiplier having all moments, justifying differentiation locally for $`y>0`$. Absolute integrability also follows from $`J(u,0)Y(u)\le Y(0)`$ and the majorant estimate above. Integrate by parts in $`y`$ using the zero-current equation. The boundary terms vanish by exponential decay at zero and $`m>r+1`$ at infinity: for fixed $`t`$ and $`r<0`$ use $`P_tf(y)\le C_t y^r`$, for $`r>0`$ use $`C_t(1+y^r)`$. Reversibility transfers $`P_t`$ onto $`c-(a+c)y`$, whose conditional mean at time $`t`$ is $`e^{-(a+c)t}(c-(a+c)y)`$. The same absolute bounds justify this transfer even for unbounded functions. The derivative is therefore

```math
b\int_0^\infty e^{-(a+2c)t}
 \{cM_r-(a+c)M_{r+1}\}\,dt
 =-\frac{a b}{a+2c}M_r .                                        \tag{7}
```


## 3. Returns to the singular set

We justify using the local expansion in the expectation of the periodic weight. Denote by $`D_t^*`$ the distance from $`X_t`$ to $`2\pi\mathbb Z`$. On exit the continuation $`U_t^*=s_t R_t`$ and the original phase take fixed small positive values, $`\eta`$ and $`4\arctan(\eta/4)`$ respectively.

Take $`q<m`$ and $`p<2c`$, both positive, sufficiently close to their upper endpoints for

```math
q-r>1,\qquad p(a+(p+1)/2)<cq .
```

If $`a+2c>0`$ also require $`q+p>1`$. These choices are possible since the second inequality becomes equality at the endpoints and $`m+2c=1+2(a+2c)`$. Choose $`p`$ first, then $`q`$, and reduce $`\epsilon`$ so that $`q<m-2\epsilon`$ and

```math
p(a+(p+1)/2+\epsilon)<\gamma<cq .
```

Keep these choices fixed as $`\lambda`$ decreases.

For some fixed $`K_0>3`$ and small $`z_0>0`$ we claim, uniformly for $`t\le0`$ and $`K_0\lambda\le z\le z_0`$,

```math
\mathbb P(\tau\le t,\ D_t^*\le z)
 +\mathbb P(\tau\le t,\ U_t^*\le z)\le K\lambda^q z^p .           \tag{8}
```

Take $`z_0`$ below both exit values. For the first term an approach after exit must first reach $`z`$ or $`2\pi-z`$ from inside this interval. Use the stopped test function
$`B(x)=x^{-p}+(2\pi-x)^{-p}+A`$.
The space generator satisfies $`\mathcal L_t B\le\gamma B`$ on the interval with a constant $`A\ge0`$ independent of $`z,\lambda`$. Near either end the generator divided by the singular term is bounded above by $`p(a+(p+1)/2)+pc/K_0+o(1)`$ as the distance to the end decreases, since the diffusion term is $`(1-\cos x)\partial_x^2`$. Choose $`K_0`$ large first and then $`A`$ large on the interior. For $`U^*`$ use $`B(u)=u^{-p}+A`$. Its noise is $`u\,dW`$ and its drift is $`c s_t-au+D(s_t,u)`$ with $`|D|\le\epsilon u`$. Thus the same bound holds on $`u\ge z`$.

Conditional on the exit at $`\tau\le t`$, optional stopping of the nonnegative discounted function gives a bound $`K z^p e^{\gamma(t-\tau)}`$ on hitting by $`t`$. One can first restrict $`\tau`$ to a finite interval and localize in space. Summing over $`\tau\in(t-j-1,t-j]`$, $`j\ge0`$, uses (5) and the convergent series with ratio $`e^{\gamma-cq}`$. This proves (8).

When $`r<0`$ a further estimate is needed **below** scale $`\lambda`$ for $`D^*`$. In a neighborhood $`|y|<2`$, fold all multiples together using $`y=(X-2\pi j)/\lambda`$. Take the subprobability law restricted to $`\tau\le t`$. Its local mass is at most $`M=K\lambda^{q+p}`$ on $`-2\le t\le0`$ by (8). Its density $`w`$ satisfies

```math
w_t=(A_\lambda w)_{yy}-(B_\lambda w)_y,\qquad
 A_\lambda(y)=\frac{1-\cos(\lambda y)}{\lambda^2},\quad
 B_\lambda(t,y)=ce^{ct}+\frac{-a\sin(\lambda y)-b(1-\cos(\lambda y))}{\lambda}.
```

Indeed the source at first exit is outside this window for small $`\lambda`$. This follows by applying Itô to periodic test functions after the stopping time. The same space-time bracket as in the main proof gives a smooth density locally, including at zero (extend the process a little beyond time zero). The local test-function expectations are continuous, so this version works for each time. The coefficients have uniformly bounded derivatives here and $`B_\lambda\ge b_0>0`$ on $`[-1,0]\times[-R_0,R_0]`$ for small fixed $`R_0`$.

Here is a uniform small-ball bound avoiding any estimate on the dependence of Hörmander's constants on $`\lambda`$. For small $`0<R<R_0`$,

```math
\sup_{-1\le t\le0} w(t,\pm R)\le K M/R^2 .
```

In fact take space radius $`R^2`$ and backward time length $`R^2`$ about either point. In rescaled coordinates the diffusion coefficient $`A_\lambda/R^2`$ is uniformly bounded above and below by positive constants, the drift is bounded and the coefficients have uniformly bounded derivatives. The rescaled density $`R^2w`$ has local mass at most $`M`$. The elementary interior parabolic mean estimate gives the bound at the center of the final time slice. To see this directly in one space dimension, change the spatial coordinate by integrating the reciprocal square root of the rescaled diffusion coefficient. This time-independent change gives an equation $`v_t=v_{xx}+d v_x+e v`$ on a fixed smaller cylinder with bounded smooth coefficients and bounded derivatives. Write $`v=e^F u`$ with $`F_x=-d/2`$ and bounded $`F,F_t`$. Then $`u`$ solves the heat equation with bounded potential. A decreasing exponential in time makes it subcaloric. Its value at the top center is bounded by a constant times the space-time integral: multiply by a cutoff equal to one near that point and zero near the sides and bottom, apply the heat kernel, and integrate the cutoff gradient term by parts. The kernel and its first derivative are bounded on the support of the cutoff derivatives. All changes have uniformly bounded factors.

Subtract from $`w`$ the supersolution $`2KM R^{-2}e^{D(t+1)}`$ with $`D>\sup|A_\lambda''-\partial_yB_\lambda|`$. The positive part $`v`$ of this difference vanishes near the sides $`\pm R`$ and satisfies

```math
\partial_t v\le (A_\lambda v)_{yy}-(B_\lambda v)_y
```

in distributions, by convex smoothing of the positive part and $`A_\lambda\ge0`$. Test with $`\exp(-h y/R^2)`$ for fixed small $`h>0`$. Because $`A_\lambda\le R^2/2`$ and $`B_\lambda\ge b_0`$, the backward generator applied to this weight is at most $`-\kappa/R^2`$ times the weight for a fixed $`\kappa>0`$. Integrating from $`-1`$ gives

```math
\int_{-R}^R v(0,y)\,dy\le M\exp(2h/R-\kappa/R^2).
```

For small $`d>0`$ take $`R`$ equal to a sufficiently small constant divided by $`\sqrt{\log(1/d)}`$. Adding back the supersolution yields

```math
\mathbb P(\tau\le0,\ D_0^*\le d\lambda)
 \le K M d(1+|\log d|).                                        \tag{9}
```

This suffices for every $`r>-1`$.

## 4. Putting the estimates together

For a smooth bounded cutoff function $`\phi`$ on the positive half-line use

```math
\phi(u)=
 \left(\frac{2\sin(2\arctan(u/4))}{u}\right)^r
 \exp(4b\arctan(u/4))\qquad (0\le u\le\eta),
```

smoothly extended with compact support. Thus $`\phi(0)=1`$ and $`\phi'(0)=b`$. On $`\tau>0`$,

```math
\frac{h_\delta(X_0)}{C e^{-\pi b}\lambda^r}
 =(R_0^\lambda)^r\phi(\lambda R_0^\lambda).
```

The contribution of $`\{\tau\le0\}`$ to **both** expectations is $`o(1)`$ for all parameters and $`o(\lambda)`$ when $`a+2c>0`$. For $`r\ge0`$ both functions are bounded by $`K\lambda^{-r}`$ and (5) suffices. For $`r<0`$ consider either $`d_*=D_0^*`$ or $`d_*=U_0^*`$. Bound by $`K(d_*/\lambda)^r`$. Above $`z_0`$ use (5). From $`K_0\lambda`$ to $`z_0`$ sum (8) in dyadic shells. These ranges together cost at most

```math
K(1+|\log\lambda|)(\lambda^{q-r}+\lambda^{q+p}).
```

Below $`K_0\lambda`$ for $`D_0^*`$ use (9) and (8), using the convergent bound $`\sum_{j\ge0}(1+j)2^{-j(1+r)}<\infty`$ for the small shells. For $`U_0^*`$ combine (8) at $`K_0\lambda`$ with Hölder and all inverse moments of $`L(0)`$. This costs at most $`K_\nu \lambda^{(q+p)(1-\nu)}`$ for arbitrarily small fixed $`\nu>0`$. These bounds prove the claim.

By comparison and (4), the leading expectation for the continued process is $`M_r`$. Also

```math
\frac{1}{\lambda}\mathbb E\big[(R_0^\lambda)^r
       (\phi(\lambda R_0^\lambda)-1)\big]\longrightarrow b M_{r+1}
```

by domination by $`K V(0)^{r+1}`$. Adding (7) where applicable, using the representation $`\rho=\mathbb E h_\delta(X_0)`$, and then reflecting gives (1) and (2).

One consequence is an exact first-point equivalent. On either side the probability of a point within distance $`x`$ of zero is asymptotic to $`K_\sigma x^{1+r}/(1+r)`$, the mean count. Indeed, for the positive side the conditional probability is $`\min(1,H(X_0))`$ with $`H`$ as in the main proof. On the event of no exit use the same comparison with power $`1+r`$ and (4). Its leading contribution is $`C e^{-\pi b}M_{r+1}x^{1+r}/(1+r)`$. Exit costs $`O(x^q)`$ for this probability with $`q>r+1`$. Reflection handles the other side.

## 5. Independent finite-size check

For the circular Jacobi problem with reference measure $`d\theta/(2\pi)`$ write $`Z_n(a,b)`$ for the normalizing integral of the unnormalized joint weight. By [Forrester and Warnaar, (1.17)–(1.18)](https://arxiv.org/pdf/0710.3981), after centering the angles,

```math
Z_n(a,b)=\prod_{j=0}^{n-1}
 \frac{\Gamma(1+(j+1)k)\Gamma(1+2a+jk)}
      {\Gamma(1+k)|\Gamma(1+\delta+jk)|^2}.
```

In the finite ensemble scaled by $`n`$, take the small-distance limit **first**. Pinning an eigenangle at the impurity in the remaining integrand changes $`a`$ to $`a+k`$. Boundedness of the pair factors permits dominated convergence. The leading coefficient is

```math
\frac{e^{-\sigma\pi b} Z_{n-1}(a+k,b)}
      {2\pi n^r Z_n(a,b)}
 = K_\sigma\frac{\Gamma(1+r+nk)}{(nk)^r\Gamma(1+nk)}
 \longrightarrow K_\sigma .
```

For $`a+k>0`$ the relative signed slope at zero (derivative in the signed coordinate) is

```math
b/n-\frac{k}{n}\mathbb E_{n-1,a+k,b}\sum_j\cot(\theta_j/2)
 =b/n+\frac{k(n-1)b}{n(a+k)} .
```

For the first equality differentiate the cross factors. Justification near the singularity follows by telescoping the product and bounding each differenced factor separately. At angular distance less than twice the displacement $`h`$ from zero the integrated difference quotient is $`O(|h|^{2a+2k})`$. Elsewhere the derivative is dominated near zero by a constant times distance to power $`2a+2k-1`$. For the second equality rotate all remaining angles together. The Vandermonde is unchanged and the individual weights now vanish at the endpoints with integrable derivative. The limit agrees with (2). Neither fixed-size check licenses exchanging the two limits.

For context, [Forrester, Li and Trinh](https://arxiv.org/abs/2008.13124) study finite-size corrections and explicit limiting density formulas at even $`\beta`$. The proof here uses the phase process for every $`\beta>0`$. [origin.py](origin.py) checks inverse gamma moments, normalizing products and, at $`\beta=2`$, the leading term and slope from a finite Toeplitz Gram matrix integrated by Jacobi quadrature. These numerical checks play no part in the proof.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
