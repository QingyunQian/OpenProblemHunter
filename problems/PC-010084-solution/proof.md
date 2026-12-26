# The critical second difference of the finite-volume sine–Gordon shift

Write $`a=\beta^2/(8\pi)`$, $`\delta=1-a`$, $`s=2\delta`$. Suppose first that $`0<a<3/4`$. With the parameters and the coupling of the question, almost surely

```math
\{r\in\mathbb R: Z_\infty^\rho\in H^r(\mathbb R^2)\}=(-\infty,s).
```

In fact let $`e`$ be a fixed unit vector, $`D_h f(x)=f(x+he)+f(x-he)-2f(x)`$. For every fixed nonnegative smooth compactly supported $`w`$ with $`\int w\rho^2>0`$, there is a deterministic $`0<C<\infty`$ independent of $`w`$ such that

```math
N^{2s}\int w(x)|D_{1/N} Z_\infty^\rho(x)|^2\,dx
 \ \xrightarrow[N\to\infty]{\ \mathbb P\ }\ C\int w\rho^2 .
 \tag{1}
```

The claim is for the particular FBSDE coupling. No optimization over couplings is involved. At $`\beta=0`$ the potential is constant in the field. All its forces, the backward correction and $`Z`$ vanish by uniqueness. That case has every regularity.

## 1. Isolating the force at high frequencies

We use [Gubinelli and Meyer](https://arxiv.org/pdf/2401.13648) (GM), with zero initial field and terminal perturbation $`g=0`$. Suppress $`\rho`$ on $`Z`$. Write $`H_b`$ for convolution with $`p_b(z)=(4\pi b)^{-1}\exp(-|z|^2/(4b))`$. In GM (2.3)–(2.4), (3.6), (4.1),

```math
\begin{aligned}
 Q_t &= t^{-1}e^{-m^2/(2t)} H_{1/(2t)},\qquad \dot G_t=Q_t^2,\\
 G_t(x)&=(4\pi)^{-1}\int_0^t e^{-m^2/r-r|x|^2/4}\,dr/r,\\
 \lambda_t&=\lambda e^{\beta^2G_t(0)/2},\qquad
 c_0=\lim_{t\to\infty}t^{-a}\lambda_t\ne0,\\
 Z_\infty&=L+E,\qquad
 L=\beta\int_0^\infty\lambda_t Q_t^2[\rho\sin(\beta W_t+\beta Z_t)]\,dt,\\
 E&=-\int_0^\infty Q_t B_t\,dt,\qquad
 B_t=Q_t(F_t^{[2]}+F_t^{[3]}+R_t).
\end{aligned}
```

The limit defining $`c_0`$ follows by subtracting $`1/r`$ on $`[1,t]`$ in the covariance. A change of overall sign convention for $`L`$ has no effect on (1). The forces are evaluated at $`W_t+Z_t`$. **The phase inside $`L`$ includes $`Z_t`$**. Expanding it in $`\lambda`$ could lose terms of precisely the regularity being tested.

Here are details of the GM bounds needed, including the spatial norms. For $`t\ge1`$ and $`p=2,\infty`$ we use

```math
\|B_t\|_p\lesssim t^{-2\delta}+t^{-3\delta}+t^{-1}.
 \tag{2}
```

Constants may depend on the fixed cutoff. Indeed, in the proof of GM Prop. 3.13(a) the charged second force and the third force before $`Q_t`$ have sup bounds $`O(|\lambda_t|^\ell t^{1-\ell})`$, $`\ell=2,3`$, and are supported on $`K=\operatorname{supp}\rho`$. This support follows from the factor of $`\rho`$ at each field insertion in the expansion, also directly from (3.2)–(3.3) by induction. In (4.1) the sources for $`R_t`$ are supported there too, as $`H_t`$ and $`DF_t`$ have their free output there. Thus the uniform sup bound of GM Lemma 4.1 on $`R`$ suffices.

For the neutral second force use GM Lemma 3.12, giving $`O(t^{-2\delta})`$ **after** $`Q_t`$. To see the same bound in $`L^2`$, in (3.40) integrate in the output point rather than taking a supremum. The difference of two translates of $`Q_t`$ has $`L^1`$ norm at most $`C t^{-1/2}|x_1-x_2|`$ by the gradient bound. The neutral kernel carries $`\sqrt t |x_1-x_2|\exp(ct|x_1-x_2|^2)`$ in the norm (3.25) with exponent $`1/2`$. Integrating first in $`x_2`$ via (3.28) and then in $`x_1\in K`$ gives $`C |K|t^{-1}|\lambda_t|^2\langle t\rangle^{-1}`$ for the $`L^1`$ bound. Interpolate with the sup estimate. These estimates are uniform in the terminal cutoff and pass to the limiting forces of GM Sec. 4 (or by distributional convergence and lower semicontinuity). On $`0<t\le1`$ polynomial losses in $`1/t`$ from the same estimates are harmless because the outer $`Q_t`$ contains $`e^{-m^2/(2t)}`$.

For $`t\ge1`$, $`Q_t`$ maps $`L^2`$ to $`H^r`$ with norm $`O_r(t^{-1+r/2})`$ for $`r\ge0`$. Thus $`E\in H^r`$ for $`0\le r<2\min(2\delta,1)`$, strictly beyond $`s`$. The integrand of $`L`$ in $`H^r`$ is $`O(t^{a-2+r/2})`$ using the cutoff, giving all $`r<s`$. The same time integrals in sup norm show that $`Z_t\to Z_\infty`$ uniformly with error $`O(t^{-\delta})`$. Also $`Z_\infty`$ is continuous, by truncating the integrals away from zero and infinity and using the outer heat kernel. All these bounds can equivalently be used for versions up to null sets in time.

For every $`f\in H^s`$ with $`0<s<2`$, $`N^s D_{1/N} f\to0`$ in $`L^2`$ by the Fourier multiplier bound $`C|\xi|^s`$ and pointwise convergence to zero. Hence it suffices to prove (1) for $`L`$.

## 2. Reduction to a spatial average

Use $`t=N^2u`$ and define

```math
K_u(z)=p_{1/u}(z+e)+p_{1/u}(z-e)-2p_{1/u}(z).
```

Then $`\|K_u\|_1\le C\min(1,u)`$ by integrating the second derivative. The scaled difference of $`L`$ is

```math
\beta\int_0^\infty A_N(u)\int K_u(z)\rho(x-z/N)
 \sin(\beta W_{N^2u}(x-z/N)+\beta Z_{N^2u}(x-z/N))\,dz\,du,
```

where $`A_N=N^{-2a}\lambda_{N^2u}e^{-m^2/(N^2u)}u^{-2}`$ tends to $`c_0u^{a-2}`$ and is bounded by $`C u^{a-2}`$, including the low scales by the mass factor. Crucially $`\int u^{a-2}\|K_u\|_1du<\infty`$.

Consequently, in $`L^2(w\,dx)`$ with almost sure $`o(1)`$ error we can use $`c_0u^{a-2}`$, $`\rho(x)`$ and $`\beta Z_\infty(x)`$ in place of their varying counterparts, by bounded convergence. Keep the free field at its exact arguments. On squaring, the spatial integral for fixed $`u,v>0`$ and $`z,z'\in\mathbb R^2`$ involves, with $`b=w\rho^2`$,

```math
\frac12\Re\int b(x)\left[
 e^{i(U_x-V_x)}-e^{2i\beta Z_\infty(x)} e^{i(U_x+V_x)}
 \right]dx,
```

where $`U_x=\beta W_{N^2u}(x-z/N)`$ and $`V_x=\beta W_{N^2v}(x-z'/N)`$.

## 3. Neutral and charged terms

By the martingale covariance rule $`\operatorname{Cov}(W_t(x),W_r(y))=G_{t\wedge r}(x-y)`$,

```math
\mathbb E e^{i(U_x-V_x)}\to
 M_{uv}(z-z')=
 \left(\frac{u\wedge v}{u\vee v}\right)^a
 \exp\left[-2a\int_0^{u\wedge v}
 (1-e^{-r|z-z'|^2/4})\frac{dr}{r}\right].
 \tag{3}
```

Indeed the excess time interval gives $`a|\log(u/v)|`$ in half the variance. On the common interval substitute $`r=t/N^2`$ and use $`1-e^{-q}\le q`$. At fixed $`x\ne y`$, all four cross covariances between the pairs at $`x,y`$ tend to the same finite $`\beta^2G_\infty(x-y)`$, by the heat formula away from the diagonal. Thus the cross covariance of differences tends to zero. The covariance of their complex exponentials with conjugation tends to zero as well by the Gaussian characteristic function. Dominated convergence in $`x,y`$ proves $`L^2(\mathbb P)`$ convergence of the first spatial integral to $`M_{uv}(z-z')\int b`$.

For $`U_x+V_x`$ the variance diverges and the cross covariance off the diagonal stays bounded. Hence for any deterministic integrable spatial test $`f`$, $`\int f e^{i(U_x+V_x)}dx\to0`$ in $`L^2(\mathbb P)`$ by the same two-point argument. The test $`b e^{2i\beta Z_\infty}`$ may be random and dependent. Approximate it in $`L^1(\mathbb P\times dx)`$ by finite sums of bounded random coefficients times deterministic integrable tests (simple rectangles are dense). The exponential has modulus one, so the error bound is uniform in $`N`$. This proves convergence to zero in $`L^1(\mathbb P)`$ with the random test.

The integrable bound of Sec. 2 now permits integration of these $`L^1(\mathbb P)`$ limits over $`u,v,z,z'`$. Thus (1) holds with

```math
C=\frac{\beta^2 c_0^2}{2}
 \int_{(0,\infty)^2}(uv)^{a-2}\iint
 K_u(z)K_v(z')M_{uv}(z-z')\,dz\,dz'\,du\,dv.
```


## 4. No cancellation at the endpoint

Up to the positive prefactor in (3), $`M_{uv}(h)`$ is $`\mathbb E\exp(-Y|h|^2/4)`$, where $`Y`$ is the sum of the points of a Poisson process of intensity $`2a\,dr/r`$ on $`(0,u\wedge v]`$. Indeed, truncate away from zero, condition on the Poisson count and sum its exponential series. Then take the monotone limit of the sums. $`Y`$ is finite by its first moment and strictly positive by infinite total intensity. For any $`0<Y<\infty`$ the Gaussian in $`h`$ has strictly positive Fourier density. The product of the two real even kernel transforms is

```math
16\sin^4(\xi\cdot e/2)\exp[-(1/u+1/v)|\xi|^2],
```

strictly positive almost everywhere. Fourier inversion against the Gaussian and averaging over $`Y`$ prove strict positivity of the inner double integral for every $`u,v`$. Absolute integrability already follows from Sec. 2. This proves $`C>0`$.

Along a deterministic subsequence the convergence in (1) holds almost surely. On $`H^s`$ membership the left side would tend to zero along the full sequence. The membership event therefore has probability zero. Nesting and a countable sequence of subcritical exponents give the simultaneous assertion. In particular this argument rules out even local endpoint regularity where the cutoff is positive, by applying the difference test inside a slightly larger localization.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
