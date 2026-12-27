# From charge domains to a law of first selection times

Fix a tolerance $0<\delta<1/2$. I use the first time the population leaves $(\delta,1-\delta)$. Exact reduction is asymptotic. The dimension of each carrier below is two throughout, independently of the number $N$ of constituents.

## Microscopic model

Use the canonical trace convention of [the related sampled-contact example](https://github.com/OpenRSI-Foundation/physics-commons/issues/10481). There are two system action and phase pairs $(Q_i,P_i)$ initialized as scalar matrices $(x_i I,\phi_i I)$, with $x_1=x,x_2=1-x$. Read amplitudes as $\sqrt{x_i}e^{i\phi_i}$. For each material constituent $a$ the two configurations have real local coupling values $u_{ia}$, for example 1 and 0 for two different internal orientations. The Hamiltonian is a sum of identical local contributions in the uniform case.

At contact $k$ sample fresh active Hermitian pairs $(A_a,B_a)=(X,\xi_{ak}Y)/\sqrt2$, with Pauli matrices, common reference coordinate $K=Z$, opposite-sign inert partners and common arbitrary unitary conjugation. Fresh pairs replace spent pairs by a canonical quarter-turn with generator $\operatorname{Tr}(B_a A'_a-B'_a A_a)$. All tape cells are prepared initially, independently across $k$. Within one cell draw the first sign fairly and multiply successively by independent signs of mean $\rho\in[-1,1]$. Thus this is a preparation of microscopic charge domains with a tunable correlation length.

A pulse $\sum_i\operatorname{Tr}(S_iQ_i)$ of integral one writes the actions into a fresh pair $(R_i,S_i)$ initially zero. Then apply, with integral $\sigma\sqrt h$ in a contact period $h$,
$$
H=\sum_a {u_{1a}-u_{2a}\over4}
\operatorname{Tr}\big((P_1-P_2)\{R_1,\{R_2,C_a\}\}\big),
\quad C_a=\tfrac12\{K,-i[A_a,B_a]\}.
$$
These are common-unitary invariant trace Hamiltonians, so the total matrix charge stays fixed. The active charges rotate about $K$ since the other factors in this sector are scalar, hence $C_a=\xi_{ak}I$ during transfer. Differentiating in the two momenta gives equal and opposite action changes. The effective increment is exactly
$$
\Delta x=\sigma\sqrt h\,x(1-x)\sum_a w_a\xi_{ak},\qquad w_a=u_{1a}-u_{2a}.
$$
All records are retained. System phases are unchanged. Take $\sigma\sqrt h\sum |w_a|<1$. The step is positive, centered and has variance $hD_N x^2(1-x)^2$, with
$$
D_N=\sigma^2\sum_{a,b}w_aw_b\rho^{|a-b|}.
$$
The covariance follows by multiplying the signs along the segment between $a$ and $b$. No size multiplier has been assigned to the effective clock.

## Correlations and time

For $w=1$ on all sites and $\rho\ne1$,
$$
D_N/\sigma^2=N{1+\rho\over1-\rho}-{2\rho(1-\rho^N)\over(1-\rho)^2}.
$$
Independent cells give $N$ and locked signs give $N^2$. For $0<\rho<1$ the small-body correction to $N^2$ is at most $(1-\rho)N(N^2-1)/3$ by summing the distances. For fixed $|\rho|<1$ the large-body growth is linear. At $\rho=-1$ even bodies cancel completely and odd ones have only the single-site strength. For $\rho=1$ a balanced signed change $\sum w_a=0$ also cancels. In a general preparation the covariance quadratic form replaces the Toeplitz sum.

Suppose $D_N>0$. At fixed step, bounded martingale convergence and summability in expectation of $hD_N x^2(1-x)^2$ force a vertex limit with the initial Born probabilities. At fixed $N$ the weak-contact limit is $dx=\sqrt{D_N}x(1-x)dW$: Taylor remainder per unit time is $O(\sqrt h)$, the bounded conditional second moments give the stopping-time tightness bound and the coefficient on the simplex is Lipschitz. Threshold passage in this limit is regular since both boundaries are interior.

Write $y=\log(x/(1-x))$, $a=\log((1-\delta)/\delta)$. The generator in $y$ is
$$
\mathcal L={D_N\over2}(\partial_y^2+\tanh(y/2)\partial_y).
$$
For $|y|<a$ and $s\ge0$ the Laplace transform of the passage time is
$$
\mathbb E_y e^{-s\tau}=
{\cosh(a/2)\cosh(by)\over\cosh(y/2)\cosh(ba)},\qquad b=\sqrt{1/4+2s/D_N}.
$$
Indeed multiplication of the Dirichlet solution by $\cosh(y/2)$ converts $\mathcal L u=su$ into $v''=b^2v$ with identical endpoint values $\cosh(a/2)$. The bounded stopped solution proves the formula. Differentiation yields
$$
\mathbb E_y\tau={2\over D_N}\big[a\tanh(a/2)-y\tanh(y/2)\big].
$$
Thus every quantile, not just the mean, scales with $1/D_N$. An equal cat at one-percent tolerance has mean $9.00643/D_N$. Zero variance means no selection for an interior start. A threshold crossing can be reversed with probability of ultimate opposite outcome $\delta$.

## Uniformity check

Let $f(x)=x(1-x)$ and $b_0=\sigma\sqrt h\sum|w_a|<1$. For $U(x)=(2x-1)\log(x/(1-x))$ one has $U''=1/f^2$. Along a single step the relative change of $f$ is at most $b_0$ by its Lipschitz constant. Taylor's integral formula sandwiches the mean increment of $U$ between $hD_N/[2(1+b_0)^2]$ and $hD_N/[2(1-b_0)^2]$. Stop at the first exit. Overshoot is at most $b_0$ in population, and the lower population after an exit is at least $\delta(1-b_0)$ on either side by the multiplicative update. Thus for $b_0\le1/2$ the exit value is $U(\delta)+O_\delta(b_0)$. Bounded stopping followed by monotone convergence justifies taking the mean. This gives the displayed mean with additive error $O_\delta(b_0)/D_N$ in physical time even in joint limits with $b_0\to0$. Holding a finite contact time fixed while extrapolating to unbounded mass is unwarranted.

This is a prepared charge-reservoir example. Neither the sign correlation length nor the material constants are universal predictions of trace dynamics.
