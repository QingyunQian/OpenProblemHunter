# Resolving a fast scale under diffusive tails

There is no general identifiable exponential time from diffusion and the same finite autocorrelation alone. A quantitative answer is possible with a remainder budget. Here is a sharp resolution test, a window and order sensitivity bound, and a local equilibrium example with a derived budget.

## Exact finite-data test

For a chosen window and hydrodynamic truncation let $H$ be the matrix of sampled tail functions (including product tails and logarithms as needed), $y$ the data, $b_i$ the sum of measurement and remainder radii. The claim being tested is
$$
y=Hc+A v_\lambda+e,\qquad (v_\lambda)_i=e^{-\lambda t_i},\quad |e_i|\le b_i .
$$
Subtract fixed terms first. For unrestricted nuisance coefficients $c$ the **exact** set of allowed amplitudes at each rate is the intersection of
$$
|w^T y-Aw^T v_\lambda|\le\sum b_i|w_i|,\qquad H^T w=0.
$$
Necessity is immediate. Sufficiency follows by separating the point from the closed sum of a subspace and a compact box. Only vertices of the annihilator intersected with the unit one-norm ball in each orthant need be tested. Equivalently solve two linear programs at fixed rate. Coefficient intervals can be included as additional linear constraints in the primal program. For a uniform time grid with integer sample indices and algebraic inputs the allowed decay factors are semialgebraic by setting $z=e^{-\lambda\Delta t}$. Intersect with the designated amplitude range and project. Distinct rates are resolved only to the extent the surviving set separates them. Multiple candidate windows and orders can be compared by reporting the hull of the union if any one model might be valid, or intersecting necessary sets if all budgets are simultaneously valid.

In particular model sets at two fixed signals $s,s'$ overlap exactly when $|w^T(s-s')|\le2\sum b_i|w_i|$ for every annihilator. This is a worst-case obstruction for **every** estimator. A free hydrodynamic coefficient can hide part of a rapid signal. Even knowing all formal power coefficients cannot allocate an exponential uniquely, since shifting $A e^{-\lambda t}$ into an unbounded beyond-all-orders remainder leaves the same asymptotic series and the same total data. The ambiguity concerns attribution, not existence of the observed correlation.

## Window sensitivity and hydrodynamic onset

For a specified subtraction leaving positive residuals $r_i$ and rigorous radii $b_i<r_i$, the two-point log-slope differs from the single-rate value by at most
$$
\frac{-\log(1-b_i/r_i)-\log(1-b_j/r_j)}{t_j-t_i}.
$$
This follows by bounding each logarithmic error separately. For two windows and orders the sum of their bounds controls their shift under a common rate. Alternatively use true signal denominators if bounding the possible fitted slopes in advance. Increasing the final time can make the bound infinite. Free coefficients require profiling first, or bounding their own uncertainty in $b_i$.

Define onset as the first time after which the true discrepancy from a specified hydrodynamic prediction stays within absolute tolerance $\delta$. If on $t\ge t_0$ the discrepancy is $A e^{-\lambda t}+R(t)$, $A>0$, with $|R|\le\eta\delta$, $0\le\eta<1$, onset restricted to that domain lies between
$$
\max(t_0,\lambda^{-1}\log[A/((1+\eta)\delta)]),\qquad
\max(t_0,\lambda^{-1}\log[A/((1-\eta)\delta)]) .
$$
Use the reverse triangle inequality before the first crossing and the triangle inequality beyond the second. Tracking the relaxation time up to fixed factors requires the logarithmic multiplier to stay bounded above and away from zero and the start time not to dominate. Across observables the overlap can suppress or delay onset independently of the rate. Uncontrolled algebraic errors prevent this inference.

## A derived budget in a local quantum model

Take two spins per site of an infinite chain. Use rate-one nearest-neighbor SWAP jumps on the first spins and independent single-site thermal resets at rate $\lambda$ on the second. Include identical on-site $Z$ fields in each species. This local interacting quantum Markov model preserves the product Gibbs state at any fixed positive temperature. The first total magnetization is conserved and diffusive. For the sum of the two centered on-site $Z$ observables, each scaled to variance one, the connected symmetrized correlation is exactly
$$
C(t)=\frac{1}{2\pi}\int_0^4 e^{-tx}x^{-1/2}(1-x/4)^{-1/2}\,dx+e^{-\lambda t}.
$$
Indeed SWAP conjugation gives the discrete Laplacian on the first spin variables, with dispersion $2-2\cos k$. The reset kills the second centered observable at rate $\lambda$. This example verifies the method in an open model. The finite-data criterion does not require Markov dynamics.

Retain terms $j=0,\ldots,K-1$ of the binomial series in $x/4$ with coefficients $\binom{2j}{j}/4^j$, integrating each to infinity. On $[0,2]$ the remainder is bounded by $2(x/4)^K$. The exact tail above two costs at most $e^{-2t}$. The polynomial extension above two costs at most $e^{-t}$ for $t\ge8$, $K\le4$, by replacing $e^{-tx}$ by $e^{-t}e^{-tx/2}$ there. Indeed the resulting full gamma integrals start at $1/\sqrt{2\pi t}$ and successive ratios are at most $(j+1/2)/(2t)$. Thus a conservative remainder is
$$
\frac{(2K-1)!!}{(8t)^K\lfloor\sqrt t\rfloor}+2(3/8)^t.
$$
At $\lambda=(\log 2)/4$ and measurement radius $10^{-6}$ the four-term relative radii at times 8, 16 and 24 are below 0.0031461, 0.0000231 and 0.0000661. The one-term radius at 24 exceeds 0.08 with this prescription. On the window starting at 80 the exponential itself fits inside measurement uncertainty forever, even for exact tail subtraction. The checks use rational bounds without fitting synthetic noisy data.
