# Connected spatial dimension of growth noise in stationary RSOS

**Partial result.** The exponent d is a short-time result for the conditional cross-site statistic with T bounded below and T = o(log r). Finite propagation and a local covariance contribution suffice for this volume law. The proof leaves T proportional to r^z unresolved and makes no inference about the proposed roughness relation in the scaling regime.

## An event-only observable

Use continuous random sequential restricted solid-on-solid deposition on a periodic lattice of side $L$. Every site has a rate-one Poisson clock. Deposit one unit if the nearest-neighbor difference bound one survives, equivalently at a weak local minimum. This Poissonizes uniform random attempts. Work in the stationary state modulo global shifts. The finite chain is irreducible. One can level an admissible surface to its maximum by filling lowest sites, then build any target above it layer by layer. The stationary law is translation invariant.

Start two independent continuations of the **same** stationary sample, sharing the entire past up to time zero. Count accepted deposits at $x$ in $(0,T]$ in the two continuations. Write $Z_x=N_x^{(1)}-N_x^{(2)}$. Only these two event records enter the estimator. A simulator can branch by replaying the same initialization and random history. No roughness measurement, height statistic, or attempted-event count is required. For a cube $B_r$ of side $r$ set
\[
 V(r,T)=\frac{\mathbb E[(\sum_{x\in B_r} Z_x)^2-\sum_{x\in B_r}Z_x^2]}
                  {2T^2 |B_r|^2},\qquad
 d_n=-\lim_{\substack{r\to\infty\\r/L\to0}}
       \frac{\log V(r,T)}{\log r}.
\]
Units are one lattice spacing and one mean attempt time. A fixed positive reference scale for $V$ inside the logarithm gives the same limit. Stationary ensembles or repeated paired windows estimate the expectation. Use fixed $T>0$ or slowly growing $T$, for instance $T=1+\log\log(r+2)$.

This is a spatial correlation dimension in the convention of the noise correlator in [Gomes-Filho et al., Eq. (12)](https://arxiv.org/pdf/2402.15576). A kernel homogeneous of degree $-s$, $0<s<d$, gives normalized block covariance of order $r^{-s}$, by dilating the two integration variables. A summable cross-site kernel with positive integral gives $r^{-d}$. The subtraction of the entire diagonal is deliberate. Independent deposition would give zero, even though almost every large box receives deposits. A spatially coherent random forcing renewed independently in each branch would instead give dimension zero. The statistic can distinguish these cases.

By conditional independence,
\[
 C_T(x,y)=\tfrac12\mathbb E Z_x Z_y
   =\mathbb E\,\mathrm{Cov}(N_x,N_y\mid h(0)),
 \qquad T^2 |B_r|^2 V=\sum_{x\ne y\in B_r} C_T(x,y).
\]
The uniform growth background cancels. So does the part predictable from the shared history. The measurement is of the **new correlated deposition noise** generated over a finite or increasing time window, including nonlinear propagation during that window. This specifies the temporal filter. It is distinct from both the unconditional zero-frequency spectrum and the support of the uncentered counts discussed in [challenge #7650](https://github.com/OpenRSI-Foundation/physics-commons/issues/7650).

## Uniform upper bound

For fixed initial state each $N_x$ increases under insertion of any attempts. Indeed the update at $x$ sets its height to
$\min(h_x+1,1+\min_{y\sim x}h_y)$, a monotone map that never decreases it on admissible surfaces. Association of independent Poisson processes thus gives nonnegative conditional covariance. One proof of association is to approximate the clocks by independent Bernoulli variables on a fine time grid, use the increasing-functions product inequality by successive conditioning, and pass to the limit using the Poisson count moment bounds.

Let $k=2d+1$. Ignore clocks farther than $b$ steps from $x$ when computing $N_x$. A different answer requires a backward chain of at least $b$ ordered marks at nearest or identical sites. The expected number of ordered chains of length $b$ starting from $x$ is at most $(kT)^b/b!$, by time simplex volume, also for repeated sites. This is an upper bound on the probability of a discrepancy. Both counts are bounded by the number of attempts at $x$, with fourth moment at most $c(1+T)^4$. Cauchy–Schwarz gives an $L^2$ error at most $c(1+T)\min(1,[(kT)^b/b!]^{1/4})$. At distance $\ell$ use $b=\lfloor\ell/3\rfloor$. The two truncated records depend on disjoint clocks conditional on the starting state. Subtract their zero conditional covariance and apply Cauchy–Schwarz again. Summing shells, with at most $c_d(1+\ell)^{d-1}$ sites, yields
\[
 \sup_{L,x}\sum_{y\ne x}C_T(x,y)\le A_d(1+T)^{d+2}.
\]
Indeed beyond $b\ge 2ekT$ the probability bound decays at least geometrically. This needs no uniform mixing estimate for the stationary surface itself.

## Why a positive lower bound survives diagonal subtraction

First the stationary acceptance probability $p$ per site is bounded away from zero uniformly in $L$. From a flat initial state the time $H(x,n)$ to reach layer $n$ satisfies
\[
 H(x,n)=E(x,n)+\max_{y=x\ {\rm or}\ y\sim x}H(y,n-1),\qquad H(x,0)=0 .
\]
The exponential waits $E$ may be generated independently when a deposition becomes enabled, since it remains enabled until the next attempt there and the clocks are memoryless. This construction has the same transition rates. A path union bound with exponential moment at $1/2$ gives
$\Pr(H(x,n)>cn)\le(2k e^{-c/2})^n$.
Taking $c=2\log(4k)$ gives speed at least $1/c$. The long-run speed is $p$ by finite-state ergodicity and the clock law, so $p\ge1/c$.

Call a site active if it would accept. An accepted event at $x$ can disable $x$ itself and can only enable other sites. Let $q$ be the stationary rate per site of self-disabling events. A non-disabling acceptance at $x$ leaves $x$ tied with its neighbors because before it they were all one higher. With probability at least $1/(2d+1)$ the next local clock among $x$ and its neighbors is $x$ again. That event disables $x$. These matched events are distinct, whence $q\ge(p-q)/(2d+1)$, or $q\ge p/(2d+2)$. Stationarity of the number of active sites gives
\[
 \sum_{y\sim x}\Pr(A_{xy})=q,
\]
where $A_{xy}$ means that an attempt at $x$ in the initial state would enable the currently inactive $y$. This uses unit clock rates and counts each newly enabled neighbor separately.

Fix such a state. Condition on all clocks except $x$. The conditional covariance over the $x$ clock is nonnegative, and so is the covariance of the conditional means over the remaining clocks by association. Restrict those other clocks to one attempt at $y$ during the second half of the window and no other events in the closed neighborhoods of $x,y$ except at $x$. This costs probability at least $(T/2)e^{-4dT}$ since the union excluding $x$ has at most $4d$ sites. If the $y$ attempt time is $s$, $N_y$ equals the indicator that the first $x$ mark came by $s$, and $N_x$ is at least the indicator that it came by $T$. The excess over that indicator is increasing in the $x$ marks. Thus the covariance is at least $(1-e^{-T/2})e^{-T}$. Averaging gives
\[
 \sum_{y\sim x} C_T(x,y)\ge
 q\, (T/2)e^{-(4d+1)T}(1-e^{-T/2})>0 .
\]
This term comes exclusively from propagation between sites.

## Dimension and comparison

Sum the last bound over the interior cube and the upper bound over the whole cube. For $r\ge4$ and $L>2r$,
\[
 \frac{c_d e^{-(4d+1)T}(1-e^{-T/2})}{T r^d}
 \le V(r,T)\le\frac{A_d(1+T)^{d+2}}{T^2 r^d}.
\]
Hence **$d_n=d$** independently of size and microscopic units, including if $T$ stays bounded below and $T=o(\log r)$. For fixed $T$, an ordinary two-scale slope also converges since the shell estimate bounds the first spatial moment uniformly, giving a relative boundary error $O_T(1/r)$ in replacing the cube pair sum by volume times the full per-site sum. Finite rebinning of the count records in time leaves their window totals unchanged. Changing the lattice spacing rescales $r$ in lattice units. No singular absolute value of continuum noise is taken.

For $T=r^z$ with $z>0$, the logarithm of the exponential factor in the lower bound divided by $\log r$ tends to minus infinity. The upper bound can lose a factor of order $r^{zd}$ after normalization. Thus these estimates cannot identify the exponent in that limit. The following numerical comparison only illustrates the distinction between observables.

| $d$ | $1/(1+d_n)$ | measured $\alpha$ | $1/\alpha-1$ |
|---|---:|---:|---:|
| 2 | 0.33333 | [0.3869(4)](https://arxiv.org/abs/1611.08445) | 1.58465 |
| 3 | 0.25000 | [0.3135(15)](https://arxiv.org/pdf/cond-mat/0005105) | 2.18979 |
| 4 | 0.20000 | [0.255(3)](https://arxiv.org/pdf/cond-mat/0005105) | 2.92157 |

The middle column substitutes a short-window exponent into a relation proposed for scaling noise. A discrepancy across these two regimes cannot falsify that relation. I withdraw that inference.

[Verification](verify.py) enumerates small slope chains, solves for their invariant distributions, and obtains separate-site moments by uniformizing the continuous-time chain. Each step adds one uniform random attempt, shifting the future counts at the attempted site by its acceptance indicator. Poisson mixing through 95 attempts at unit time suffices for these checks since the mean is at most nine. They confirm stationarity of the activity flux and positive off-site covariance independently of the asymptotic argument.
