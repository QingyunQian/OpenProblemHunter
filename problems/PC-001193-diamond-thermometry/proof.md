# A uniform fixed-gap obstruction to diamond thermometry

Qingyun Qian · PC-1193

## Result

Consider the standard linear pointlike two-level Unruh–DeWitt detector in the massless Minkowski vacuum in $3+1$ dimensions, to leading nonzero order in the coupling. Use $\hbar=c=k_B=1$, real nonzero switching supported in a proper-time interval of total length $L$, and a constant proper gap $E>0$. We require finite response, as motivated by [Challenge #2913](https://github.com/OpenRSI-Foundation/physics-commons/issues/2913). This includes all smooth compact switches. Mere continuity can fail. Put

$$
\beta=\frac{2\pi}{a}\tanh(aL/4),\qquad
\beta|_{a=0}=\pi L/2,\qquad y=\beta E .
$$

This is the midpoint inverse temperature of [Martinetti and Rovelli](https://arxiv.org/abs/gr-qc/0212074), in terms of total **proper** lifetime. In the accelerated case the diamond's spatial half-width is $\sinh(aL/2)/a$.

Let $F_+,F_-$ denote the excitation and de-excitation response with the same common prefactor omitted, $J=\int\chi^2\,d\tau$, $\phi(x)=x/(e^x-1)$ continued at zero. There is an absolute constant $c>0$ such that for any switch and all parameters

$$
\frac{2\pi\beta F_+}{J}\ \ge\ (1+\delta)\phi(y),\qquad
\delta=\frac{c}{(1+aL)^2}.
\tag{1}
$$

Consequently with $r=e^{-y}$,

$$
\frac{F_+}{F_-}\ \ge\ r\frac{1+\delta}{1+r\delta}> r,\qquad
1-\frac{\beta_{\rm eff}}{\beta}
\ \ge\ \frac{\delta(1-r)}{(1+\delta)y},\qquad
\beta_{\rm eff}=\frac{\log(F_-/F_+)}{E}.
\tag{2}
$$

Thus exact balance is impossible at finite lifetime. Inertial switches cannot approximate the diamond ratio with arbitrarily small **relative** error at $y$ bounded away from zero. At $y\downarrow0$, where all ratios near one can look alike, the inferred inverse-temperature slope remains separated. The bound on the relative inverse-temperature error weakens at unbounded $y$.

There is controlled approximate agreement for large $aL$ at fixed $2\pi E/a$. Its optimal leading switching correction is computed in Section 3 and dominates the finite-lifetime shift of the modular temperature.

## 1. Moving the stationary kernel into diamond time

The stationary vacuum pullback and spectral density with our convention are

$$
W_a(u)=-\frac1{4\pi^2}\left(\frac{a/2}{\sinh(a(u-i0)/2)}\right)^2,\qquad
\int e^{-i\omega u}W_a(u)\,du=\frac{\phi(2\pi\omega/a)}{2\pi(2\pi/a)}.
$$

Use the $a\downarrow0$ limits, in particular $(-\omega)_+/(2\pi)$ on the right. See [Fewster, Juárez-Aubry and Louko](https://arxiv.org/abs/1605.01316) for the stationary response convention. The spectral difference at opposite frequencies is linear, so convolution with the even squared Fourier amplitude of a real switch gives

$$
F_- - F_+= EJ/(2\pi).
\tag{3}
$$

Initially use $\chi\in C_c^\infty(-L/2,L/2)$. Set $b=aL/4$, $\kappa=2\pi/\beta$ and use a new clock $s$ on the full real line, with midpoint derivative one, by

$$
\tanh(a\tau(s)/2)=\tanh b\,\tanh(\kappa s/2),\qquad
\tau(s)|_{a=0}=(L/2)\tanh(2s/L).
$$

Then

$$
\tau'(s)=\frac1{1+\operatorname{sech}^2 b\,\sinh^2(\kappa s/2)},\qquad
\tau'(s)\tau'(v) W_a(\tau(s)-\tau(v))=W_\kappa(s-v).
$$

The kernel identity follows by the hyperbolic difference formula. For the boundary values, continue the first time slightly below and the second above the real line in the holomorphic identity on compact subintervals. The increasing analytic change of clock preserves these boundary prescriptions. This is the conformal cancellation used for scaled detectors, but here the phase is kept at the **original constant proper gap**.

Put $f(s)=\chi(\tau(s))e^{-iE\tau(s)}$, $T=\int |f|^2ds$ and $m=J/T=\int \tau' |f|^2ds/T\in(0,1)$. Define a probability law for $X=\beta\omega$ by the density $|\widehat f(\omega)|^2/(2\pi T)$ in $\omega$, with transform $\widehat f(\omega)=\int e^{i\omega s}f(s)\,ds$. Fourier inversion and the expectation of $i\partial_s$ give

$$
2\pi\beta F_+=T\,\mathbb E\phi(X),\qquad
\mathbb E X=my .
\tag{4}
$$

The real envelope's derivative integrates out. The function $\phi$ is decreasing and strictly convex. Indeed $\phi(x)=(x/2)\coth(x/2)-x/2$ and

$$
\phi''(x)=\tfrac12\operatorname{csch}^2(x/2)
\big((x/2)\coth(x/2)-1\big),\qquad \phi''(0)=1/6 .
$$

Already Jensen gives $F_+/F_-\ge e^{-my}>e^{-y}$ by (3). Uniformity over profiles needs more because $m$ can approach one.

## 2. A uniform gap over all profiles

Let $c_0=\inf_{\mu\ge0,|v|\le1}\phi''(\mu+v)/\phi(\mu)>0$. Positivity follows by continuity on compact sets and the uniform limit $e^{-v}$ as $\mu\to\infty$. Taylor's formula out to distance one and monotonicity of the tangent remainder on each side give

$$
\phi(x)\ge\phi(\mu)+\phi'(\mu)(x-\mu)
+\tfrac12 c_0\phi(\mu)\min\{(x-\mu)^2,1\}.
$$

If $m\le15/16$, Jensen alone gives (1) with $\delta=1/15$, because $\phi(my)/m\ge\phi(y)/m$. Otherwise, for

$$
R=\frac{\beta}{\pi}\operatorname{arsinh}(\cosh b)
$$

one has $\tau'\le1/2$ off $[-R,R]$. Thus less than $1/8$ of the $L^2$ mass of $f$ lies outside it. Put $w=\pi/(16R)$. The Fourier projection onto any band of radius $w$, applied after truncation to $[-R,R]$, has operator norm at most its Hilbert–Schmidt norm $\sqrt{2Rw/\pi}=1/\sqrt8$. The discarded part contributes at most another $1/\sqrt8$ in normalized norm. Hence every such band carries at most half the frequency probability, in particular the band centered at $my/\beta$.

Using the tangent inequality in (4) gives (1) with
$\delta=(c_0/4)\min\{1,(\beta w)^2\}$.
Since $\operatorname{arsinh}(\cosh b)\le1+b$ for $b\ge0$ (differentiate), both cases admit the common constant
$c=\min\{1/15,(c_0/4)(\pi^2/16)^2\}$.
Equation (3) gives (2), using $\log(1+\delta)-\log(1+r\delta)\ge\delta(1-r)/(1+\delta)$.

For a real compactly supported $L^2$ switch, finite response is equivalent to the zero extension being in $H^{1/2}(\mathbb R)$. Indeed the two shifted spectral weights together, after even symmetrization and addition of a constant, are comparable to $1+|\omega|$ by their large-frequency limits. Equation (3) also follows directly by symmetrizing the difference. Approximate in this Sobolev norm by shrinking support slightly about the midpoint and mollifying inside the interval. Dilation tends strongly to the identity, first for smooth functions and then by density and uniform boundedness near dilation one. The response quadratic forms are continuous in this norm. Equations (1)–(3) therefore extend without any modular regularity assumption on rough endpoints.

## 3. Sharp approximation regime under acceleration

For $a>0$ put $\beta_U=2\pi/a$, $\varepsilon=\beta_U/L$, $x=\beta_U E$. Uniformly on any compact range $0\le x\le M$, as $\varepsilon\to0$,

$$
\inf_\chi \frac{2\pi\beta_U F_+}{J}
=\phi(x)+\frac{\pi^2}{2}\phi''(x)\varepsilon^2+o_M(\varepsilon^2).
\tag{5}
$$

The infimum allows the profile to change with duration and gap. One asymptotically optimal switch is $\chi(\tau)=\cos(\pi\tau/L)$ inside the interval and zero outside. Smooth approximations give the same leading result. For this switch the excess over $\phi(x)$ is bounded above by
$\tfrac12\|\phi''\|_\infty\pi^2\varepsilon^2$ even before taking the limit.

To prove (5), normalize the rescaled real profile $g$ on $[-1/2,1/2]$ to unit $L^2$ norm. By the proper-time spectral formula, the excess is

$$
\int B_x(\varepsilon u)|\widehat g(u)|^2\,\frac{du}{2\pi},\qquad
B_x(z)=\tfrac12(\phi(x+z)+\phi(x-z))-\phi(x).
$$

Uniformly in the given range, $c_M\min\{z^2,1\}\le B_x(z)\le\tfrac12\|\phi''\|_\infty z^2$ with $c_M>0$, by strict curvature on $[-1,M+1]$ and monotonicity in $|z|$. The second derivative is bounded by its formula and decay. The normalized cosine has derivative norm squared $\pi^2$, so dominated convergence proves the upper result.

For the lower bound take a sequence with excess $O(\varepsilon^2)$ and pass to a subsequence with $x\to x_0$. The integrals of $\min(u^2,\varepsilon^{-2})$ against the normalized Fourier laws are bounded. For any fixed $K$ the tail probability beyond $K$ is eventually $O(K^{-2})$. Together with the common time support this gives strong $L^2$ subsequential compactness. Indeed each fixed band truncation on that support is Hilbert–Schmidt and the tail is uniformly approximable along the sequence. The limit $g_0$ has norm one. Divide by $\varepsilon^2$, restrict to $|u|\le K$, pass to the limit there and send $K\to\infty$. The resulting lower bound is $\phi''(x_0)\|g_0'\|_2^2/2$, with infinite cost outside $H^1$. In the finite case the zero extension implies Dirichlet boundary values, so Poincaré gives $\|g_0'\|_2^2\ge\pi^2$. This subsequence proof establishes uniformity, and equality of the leading cost forces a normalized first Dirichlet mode up to sign in every convergent subsequence.

Finally $y=x\tanh(aL/4)$ differs from $x$ by $O_M(e^{-aL/2})$. For fixed $x>0$ the cosine switch therefore gives

$$
\frac{F_+/F_-}{e^{-y}}-1
=(1-e^{-x})\,\frac{\pi^2\phi''(x)}{2\phi(x)}
\left(\frac{2\pi}{aL}\right)^2+o((aL)^{-2}).
$$

The coefficient is optimal by monotonicity of the ratio in $F_+/J$ at fixed gap. This is controlled agreement with the midpoint ratio in the long accelerated limit. The switching correction is polynomially larger than the exponentially small difference from the eternal Unruh prediction. Simply matching the leading ratio in that regime cannot resolve the finite-lifetime shift.

## Scope and context

The result concerns the standard perturbative probability ratio. No claim is made about strong coupling or a different spacetime dimension. The clock transformation is related to [Su and Ralph's scaled-gap construction](https://arxiv.org/abs/1507.00423). For background on finite-time effects see [Shevchenko](https://arxiv.org/abs/1607.07071) and [Waiting for Unruh](https://arxiv.org/abs/1605.01316). The uniform comparison uses the frequency distribution of the **proper-gap** phase after clock change. The optimization in (5) allows duration-dependent sequences of real switches.
