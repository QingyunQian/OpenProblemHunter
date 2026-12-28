# A moving shear band yields two noncommuting creep exponents at one steady flow law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Consider a band sweeping $N$ serial slices of equal width. In the yielded state let $\dot\gamma=A(\sigma-\sigma_c)^{1/n}$ with $n=0.41$. Write $\delta=\sigma-\sigma_c>0$. Before the band enters a slice its structural coordinate is pinned. During passage it moves through a bottleneck
$$
             \dot z=A(\delta+s+cz^2)^{1/n}.
$$
Here $s$ is the amount by which the local maximum yield stress falls below the sample maximum. The fraction transformed is the fraction of completed slices, and each contributes its steady rate after passage. This is a serial front model of localized creep with negligible precursor strain. Time per unit swept length is the mean slice time. Multiply by the band travel distance to obtain total time.

Write $b=1/n-1/2$. Integrating from minus to plus infinity gives $C(\delta+s)^{-b}$ with $C=\sqrt{\pi/c}\,\Gamma(b)/(A\Gamma(1/n))$. Fixed nonzero entrance and exit cutoffs change this only by bounded terms. In a spatially uniform transient all $s=0$ and the exponent is $b=1.9390$.

## Edge statistics and size

Take one critical slice and a continuum of easier slices with cumulative fraction $s^a$ on $[0,1]$, $0<a<b$. Quantile discretization gives $s_j=(j/N)^{1/a}$ for $0\le j<N$. In units of $C$ the passage mean differs from
$$
 I(\delta)=a\delta^{a-b}\int_0^{1/(1+\delta)}t^{a-1}(1-t)^{b-a-1}\,dt
$$
by between zero and $\delta^{-b}/N$, by monotonicity. For one fixed critical slice and iid other deficits the exact expectation is $(1-1/N)I+\delta^{-b}/N$. In the continuum regime the relative variance is $O(1/(N\delta^a))$ by the same integral with exponent $2b$.

Hence the continuum exponent is $b-a$ when $N\delta^a\gg1$. In the opposite regime, for quantiles the critical term dominates by the same bound and the integral estimate, restoring exponent $b$. With $a=0.74$ the continuum exponent is 1.1990. This value illustrates a required edge law, not an independent measurement of it. At $a=b$ the continuum integral grows logarithmically and above it is finite. An atom at zero restores $b$ even in the continuum.

## What an averaged experiment measures

For a fixed set of slice times and a random spatial permutation, the completion time for the first fraction $r$ of slices has expectation $r$ times the total time up to integer rounding. Its relative fluctuations vanish in the continuum regime by sampling without replacement. Thus a fixed fractional approach to steady rate has this same scaling in that regime. With only one slow slice, the ensemble curve may instead show a plateau before final completion. For a threshold distribution $P(dc)$ and sample completion fraction $F_c(t)$, the measured normalized approach is
$$
 \frac{\int(\sigma-c)_+^{1/n} F_c(t)\,P(dc)}
 {\int(\sigma-c)_+^{1/n}\,P(dc)} .
$$
Equal sample weighting of crossing times is generally inequivalent. The code illustrates the sharp completion limit of this formula for a uniform spread of thresholds, and checks quantile and iid finite-size predictions. The continuum fit gives 1.1990 while 64 slices approach 1.9390 at the smallest offsets. Testing the mechanism requires measuring the local peak-stress distribution, spatial order and sample-specific thresholds. Neither irrelevance of preparation nor persistence of the fitted exponent follows from the steady law alone.
