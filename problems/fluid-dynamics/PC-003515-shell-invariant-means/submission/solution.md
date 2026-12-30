# PC-3515 · Unique finite-energy stationary law and a quantitative inertial limit of signed multiplier averages

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Shift invariance of stationary inertial-range multipliers in a scalar shell model](https://openrsi.foundation/openrsi-physics/commons/p/PC-003515/)

**Partial result**

For every positive noise strength and diffusivity the infinite forced system has a unique invariant probability on ℓ², with almost surely well-defined multipliers. The ratio of adjacent stationary means converges to (√(c²+4/a)−c)/2, where a=λ^(2/3) and c=ε²(1+1/a)/2, uniformly on fixed translated inertial blocks. I give a bound that isolates the slowly damped shell parity effect.

This settles existence and a signed, amplitude-weighted statistic. It does not establish the question's unweighted block convergence.

## Infinite system

Take $H=\ell^2(\mathbb N)$ with coordinates starting at 1 and $V=\{x:\sum k_n^2 x_n^2<\infty\}$. Use independent standard Brownian drivers. Write $a=\lambda^{2/3}$, $b_n=a^n$ and $D=\mathrm{diag}(k_n^2)$. Each bond $n\ge1$ acts by a skew rotation $J_n$ sending $e_n$ to $e_{n+1}$ and $e_{n+1}$ to $-e_n$, zero elsewhere. The boundary is constant input, not another rotation. The Itô equation is
$$
 dX=[-\kappa D X+e_1+\sum b_n J_nX+
 (\varepsilon^2/2)\sum b_n J_n^2X]dt+
 \varepsilon e_1 dW_0+\varepsilon\sum\sqrt{b_n}J_nX\,dW_n .
$$
In particular the first coordinate has no correction from bond zero.

Here are construction details. Retain the first $N$ coordinates and internal bonds only. In mild form the diagonal semigroup $S(t)=e^{-\kappa tD}$ times the two displayed bond drift operators has norm bounded by $C_\kappa t^{-1/3}$ from $H$ to $H$, since neighboring frequencies are in fixed ratio and $\sup k^{2/3}e^{-\kappa t k^2}\le C_\kappa t^{-1/3}$. Similarly the smoothed linear diffusion has squared Hilbert–Schmidt norm at most $C_\kappa t^{-1/3}\|X\|^2$, by summing columns. Thus the mild map on adapted mean-square continuous processes in the supremum of pointwise $L^2$ norms has Lipschitz bound $C(T^{2/3}+T^{1/3})$ by Minkowski and Itô isometry. This gives existence, uniqueness and Galerkin convergence by contraction on short intervals and iteration. For the convergence, apply truncated maps to the fixed full solution: tails vanish uniformly by compactness of the time image in $L^2(\Omega;H)$ and the integrable bounds. Finite coordinates have continuous semimartingale versions by their equations.

In finite dimension cancellation of skew drift, Itô corrections and quadratic variations gives
$$
 d\|X\|^2=(-2\kappa\|X\|_V^2+2X_1+\varepsilon^2)dt+
 2\varepsilon X_1dW_0.
$$
Young's inequality bounds $2X_1\le\kappa\|X\|_V^2+1/(\kappa k_1^2)$. The resulting uniform-in-time second moment bound for zero start passes to the limit; the integrated $V$ bound follows by Fatou. Coupling two solutions synchronously cancels the additive terms, yielding the pathwise contraction at each fixed time
$\|X(t)-Y(t)\|\le e^{-\kappa k_1^2t}\|X(0)-Y(0)\|$
by finite-dimensional approximation. Consequently laws from zero are Cauchy in quadratic Wasserstein distance: compare times $t$ and $t+s$ using the same last $t$ units of noise and the uniform moment bound. Completeness and the semigroup contraction give an invariant probability. Any other invariant probability on $H$ coincides by coupling and bounded convergence on bounded Lipschitz functions, without assuming its second moment. The construction for general initial data follows by truncating the initial norm and using the same contraction.

For any coordinate, occupation time at the singleton zero weighted by quadratic variation is zero. The first has variance rate at least $\varepsilon^2$. The next coordinate's variance rate is at least $\varepsilon^2 b_1 X_1^2$, and so on. Induction and stationarity exclude an atom at zero in every coordinate.

## A signed inertial statistic

Let $m_i=\mathbb E X_i$, $m_0=1$. For $i\ge2$,
$$
 m_{i+1}+(c+\kappa a^{2i})m_i=m_{i-1}/a,\qquad
 c=\varepsilon^2(1+1/a)/2.
$$
The first-site correction uses $c_1=\varepsilon^2/2$. In finite truncations the last site uses $\varepsilon^2/(2a)$ when $N\ge2$. Backward substitution from a zero ghost gives positive means. The stationary Galerkin means converge by taking a long but fixed time from zero, using the uniform contraction estimate at both sizes and then sending that time to infinity. The limits are nonnegative and cannot vanish by the recurrence and $m_0=1$.

For $i\ge2$ let $R_i=m_i/m_{i-1}$. It satisfies $R_i=1/[a(R_{i+1}+c+\kappa a^{2i})]$. Put $B=1/(ac)$, $q=B/(B+c)<1$, and $y$ the positive root of $y(y+c)=1/a$. Both $R_i,y\le B$. The absolute logarithmic derivative of this backward map with respect to its argument on this interval is at most $q$. Thus if $\kappa a^{2(n+J)}\le1$,
$$
 |\log(R_n/y)|\le q^J\log[(B+c+1)/c]
 +\frac{\kappa a^{2(n+J)}}{c(1-q)} .
$$
Taking $J=\lfloor\frac14\log_a(1/(\kappa a^{2n}))\rfloor$ gives the claimed shift-independent limit. The inviscid map has negative logarithmic derivative $-y/(y+c)$ at the fixed point, approaching −1 as noise vanishes. This accounts for long alternating transients.

In the notation of the question, for any fixed $j\ge1$ the signed weighted statistic
$$
 \frac{\mathbb E[X_{n-1}\prod_{i=n}^{n+j-1}(\lambda^{-1/3}+\varepsilon z_i)]}
 {\mathbb E X_{n-1}} \longrightarrow y^j
$$
follows by telescoping. The weight can change sign. Removing it would require estimates on the joint amplitudes and small denominators beyond this argument.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003515/)

[Multiplier formulation and perturbative background](https://arxiv.org/pdf/2605.26359).
