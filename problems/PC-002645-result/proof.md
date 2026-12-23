# Close encounters force divergence of the uniform Coulomb pair moment for γ above 7/5

[PC-2645](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2645)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For independent initial phase points from a smooth compactly supported probability density, for every 7/5 < γ < 2 and fixed T > 0 the supremum of the stated moment diverges in probability. This already happens on shrinking time intervals, for the exact repulsive evolution. It leaves 1 < γ ≤ 7/5 open.

## Argument

### Parameters

This concerns the supremum, not a fixed time or a time integral, and therefore does not disprove a weak Vlasov limit. See [Kiessling's conditional result](https://doi.org/10.1007/s10955-014-0934-x). Centering the sample does not change its relative motions. We work before recentering, with velocities and positions bounded by fixed constants initially. Positive Coulomb and harmonic pair potentials and conservation of energy exclude collisions and finite-time blowup for each finite sample with distinct points.

Put $p=1+\gamma$. Choose
$$
 2/p<b<5/6,\qquad 1/3<a<2-2b,\qquad a<b .
$$
Set $R=N^{-b}$ and $\tau=N^{-a}$. We show that with probability tending to one some pair reaches distance at most R before time $\tau$. The contribution of this pair alone is at least $N^{bp-2}\to\infty$.

### Initial geometry and velocities

Fix a large constant L, chosen below. Connect initial points within $L\tau$. With high probability all connected components have size at most a fixed K independent of L. Indeed for k points forming a connected set, a tree exposure costs at most $C_{k,L} N^k\tau^{3(k-1)}$ after the union over labels. Take $k=K+1$ with $1+K(1-3a)<0$. Also with high probability each sampled point has at most $C(Nr^3+\log N)$ neighbors within radius r for all $r\ge L\tau$ up to the initial diameter. Condition on that point and use bounded density, binomial tails, and a union bound over labels and dyadic radii, rounding up. The constants for these bounds may be chosen uniformly for fixed L, with the high-probability starting size depending on L.

Stop if any distance reaches R or if any displacement from its starting point reaches $L\tau/4$. If initially below R the conclusion already holds. Until stopping, cross-component distances are at least half the initial ones. Summing inverse square distances by dyadic shells and dividing by N shows the external acceleration on each particle is bounded by
$$
 C(1+\log N/(N\tau^2)).
$$
The harmonic part is bounded too. The **integral** of this bound up to $\tau$ is $o(1)$, even when the displayed instantaneous bound grows.

For each initial component use its kinetic energy plus its internal nonnegative pair potentials with weight $1/N$. The starting energy is bounded by $K v_{\max}^2/2+O(K^2/(NR))+O(K^2/N)$ up to constants depending on the initial support and spring coefficient. Here $b<1$. Its derivative is just work by the exterior. The derivative of the square root of one plus the energy is bounded by $\sqrt{K/2}$ times the maximum external acceleration by Cauchy–Schwarz. Hence all speeds up to stopping are bounded by a fixed constant depending on K and the initial support. Choose L larger than eight times this bound, which is possible since K was chosen independently of L. For large N the displacement stop cannot occur first.

### A freely approaching isolated pair

Call two labels successful in free flight if their relative speed is between two fixed positive constants and at some $t_*\in[\tau/2,3\tau/4]$ the free relative position has norm at most $R/8$. Constants can be chosen so that a pair succeeds with probability comparable to $\tau R^2$, with a uniform upper bound of this order conditional on either label's initial phase point. In fact choose a product neighborhood in phase space on which the density is bounded below, and two disjoint small velocity balls there. Restrict the first position to an inner ball. For the second position the tube about the relative-motion segment has volume comparable to $\tau R^2$ since $R=o(\tau)$, and lies in the positive neighborhood. The upper bound uses bounded density and the same tube estimate.

The count Y of such pairs has mean of order $N^2\tau R^2\to\infty$. Its variance is at most $C(\mathbb E Y+N^3(\tau R^2)^2)$ by disjoint independence and the conditional estimate. Thus $Y/\mathbb E Y\to1$ in probability. The expected number having any third point initially within $L\tau$ of either member is at most $C N\tau^3\mathbb E Y=o(\mathbb E Y)$. By Markov there is with high probability a successful isolated pair. Enlarge L initially to include their separation well inside $L\tau$, for instance exceeding 32 times the maximum initial relative speed plus 32. This component consists of exactly the two particles.

### Relative motion up to the encounter

Suppose no distance reaches R by $\tau$. For the chosen pair let z be the relative vector, $z_0(t)$ its free flight. The external force difference (including the harmonic relative term) is bounded up to $t_*$ by
$$
 D_N |z(t)|,\qquad D_N=C(1+\log N+\log N/(N\tau^3)).
$$
Indeed the segment between the two particles stays at distance at least a fixed fraction of each third particle's initial distance from the first. This follows from the displacement bound, the initial pair separation at most $L\tau/16$ for large N, and isolation. Bound the derivative of the Coulomb force by a constant times the inverse cube of that distance and sum the shells. Speeds give $|z|=O(\tau)$. The external contribution to the relative displacement error by any $t\le t_*$ is at most $C D_N\tau^3=o(R)$ since $3a>1>b$.

For the internal Coulomb contribution bootstrap $|z(s)-z_0(s)|\le R/4$. If $v_*>0$ is the speed lower bound then
$$
 |z(s)|\ge\max(R,v_*(t_*-s)-3R/8)\ge c(R+t_*-s)
$$
for some fixed positive c, using the assumed absence of any R encounter. The twice-integrated repulsion up to $t\le t_*$ is bounded by
$$
 \frac C N\int_0^t\frac{t-s}{(R+t_*-s)^2}\,ds
 \le \frac C N\log(1+\tau/R)=o(R).
$$
The sum of the two errors is strictly below $R/4$ for large N, closing the bootstrap by continuity from zero error. This contradicts $|z(t_*)|\ge R$ since the free pair is within $R/8$. The high-probability divergence follows, ruling out even tightness and hence a bounded expectation of the supremum in this range. The cutoff $7/5$ here is a restriction of the isolated-component argument, not a prediction of a sharp physical transition.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
