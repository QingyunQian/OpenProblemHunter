# A finite-support obstruction to the quenched limit in PC-14840

**Setting.** Use the [listed model](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/c34284739ba7c932297d5a40e049d41107e48bf8/data/commons/p/742.json) with fixed origin, environment, absolute values of the velocity components and specular dynamics. Only the signs of the three components are sampled. Work with any environment for which the stipulated deterministic trajectories exist for the allowed signs. If a singular collision needs a convention, any fixed deterministic convention works. The argument applies wherever the quenched law is defined. No assertion about a particular exceptional set of billiard singularities is needed.

**Proposition.** The quenched path laws have no subsequence converging weakly to a Brownian motion with nonzero covariance matrix. In particular, the positive-definite diagonal case in PC-14840 is impossible.

**Proof.** Fix the configuration ω. A sign triple s fixes the whole path. At observation scale T, the conditional law on the continuous path space is

$$
P_{T,ω}=\sum_{s\in S_ω} p_{s,T,ω}\,\delta_{\gamma_{s,T,ω}},\qquad
\gamma_{s,T,ω}(t)=T^{-1/2} X_{s,ω}(Tt),\quad |S_ω|\le 8.
$$

The weights sum to one. An environment-only nontrapping condition leaves this count unchanged. Conditioning on trajectory escape may discard signs and renormalize their weights when that conditional law exists. Even allowing the weights to depend on T cannot increase the count.

Suppose some subsequence converges to Brownian motion with covariance Σ ≠ 0. Choose a unit vector u with $u^T Σ u>0$. Evaluation followed by projection, $f(γ)=u^T γ(1)$, is continuous for the uniform path topology. Thus the pushforwards must converge weakly to a nondegenerate real Gaussian. Take nine disjoint open intervals of positive Gaussian mass. The open-set inequality for weak convergence forces positive mass in each interval eventually, simultaneously since there are only nine. Every pushforward here is supported on at most eight points. This is a contradiction. ∎

**Quantitative check.** At least one projected atom has mass $a\ge1/8$. At its location x the distribution function F jumps from F(x−) to F(x). For any continuous distribution function G,

$$
2\sup_y |F(y)-G(y)| \ge |F(x)-G(x)|+|F(x-)-G(x)| \ge a.
$$

This gives the uniform lower bound 1/16. The open-interval proof already excludes weak convergence independently of this bound. Singularity at each finite T by itself would not suffice.

**Scope.** This argument does not concern averaging over Poisson environments, a diffuse distribution of starting points, or sampling a continuum of initial directions. The [Lutsko–Tóth paper, 5 December 2019](https://arxiv.org/abs/1912.02492) studies a joint scaling regime, and its theorem is unaffected. The fixed-density annealed problem, with trapping handled appropriately, is left open.