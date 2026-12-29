# PC-4661 · Creep threshold variation separates three fluidization times in a serial band model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4661) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12095#issuecomment-8175696820) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/d9effe6f0a0b352fbf08763f579871391dd185e0/problems/soft-matter/PC-004661-creep-crossover)

Consider a band sweeping $N$ serial slices of equal width. Following [Sec. III.1 of the creep study](https://arxiv.org/abs/2501.17952), take $\sigma=\sigma_d+A_{\rm HB}\dot\gamma_{\rm ss}^{\,n}$ with common $\sigma_d=0.144$ and $n=0.41$ after yielding. The distinct sample threshold $\sigma_c>\sigma_d$ controls access to that branch. The transient law below is a modelling assumption with its own kinetic factor $A$. Write $\delta=\sigma-\sigma_c>0$. Before the band enters a slice its structural coordinate is pinned. During passage it moves through a bottleneck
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

For a fixed set of slice times and a random spatial permutation, the completion time for the first fraction $r$ of slices has expectation $r$ times the total time up to integer rounding. Its relative fluctuations vanish in the continuum regime by sampling without replacement. Thus a fixed fractional approach to steady rate has this same scaling in that regime. With only one slow slice, the ensemble curve may instead show a plateau before final completion.

### Sample thresholds and a common flowing branch

For a stress above $\sigma_d$, each mobile sample has the same asymptotic rate $[(\sigma-\sigma_d)/A_{\rm HB}]^{1/n}$. Immobile samples contribute zero. The normalized mean approach is consequently

$$
H(t;\sigma)=
\frac{\int_{c<\sigma} F_c(t)\,P(dc)}
{P(c<\sigma)}.
$$

Here $c$ labels a sample creep threshold, unrelated to the local curvature in the bottleneck equation. The observation levels must be defined relative to the mobile fraction when some samples remain arrested. The verifier uses sharp completion $F_c(t)=\mathbf1_{t\ge T_c}$, $N=4096$, and 401 equally weighted thresholds from 0.1993 to 0.2007. At $\sigma=0.201$ and $0.2005$, it reports the first time at 90% of that ensemble's asymptotic mean. This simplified completion law is used only for the illustration and quantile formulas.

### Ensemble scaling above the upper edge

Fix a preparation. Let $c=c_+-x$, $P(x\le z)=(z/w)^\kappa$ for $0\le z\le w<c_+-\sigma_d$, $\kappa>0$. Approach from $\sigma=c_++h$ with $h\downarrow0$. Every sample now flows. In the scaling limit $T_c=K(h+x)^{-\beta}$ use the **single-sample** $\beta=b$ at fixed size or $\beta=b-a$ for the continuum taken first, with a common $K>0$. For the arithmetic mean of completion times, changing variables $x=hy$ gives

$$
E T_c=\frac{K\kappa h^{\kappa-\beta}}{w^\kappa}
\int_0^{w/h} y^{\kappa-1}(1+y)^{-\beta}\,dy.
$$

The mean diverges with exponent $\beta-\kappa$ for $\kappa<\beta$, logarithmically at equality, and stays finite for $\kappa>\beta$. In the uniform case the two exponents for this mean are about 0.939 and 0.199. For sharp completion the time to a fixed fraction $0<r<1$ of the **mean rate** is instead

$$
t_r=K[h+w(1-r)^{1/\kappa}]^{-\beta}.
$$

Thus at fixed nonzero width its exponent is zero, while the time for the final approach to unity (essential supremum of sharp times) is $Kh^{-\beta}$. A serial front with an asymptotically linear fraction transformed up to completion has the same boundedness at fixed $r<1$ by dominated convergence and monotonicity. A smooth approach which never reaches unity requires an explicit tolerance. If $w=w_N$ collapses with system size and $w_N/h\to0$, all sharp times recover the single-sample power for the applicable slice regime, e.g. $Nh^a\gg1$ for continuum scaling. The limits need not commute. These statements give tests involving both the measured threshold width and the local deficit edge. They do not infer either distribution from $n$.


## Scope of the conclusion

A conditional scaling law for preparation-dependent slice deficits, threshold width and the order of limits. The distributions, front kinetics and operational tolerance in actual glasses require independent measurement.

[Sources and reproduction](README.md)
