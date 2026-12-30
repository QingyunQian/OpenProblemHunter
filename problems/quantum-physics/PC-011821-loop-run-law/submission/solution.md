# PC-11821 · A sharp long-run survival envelope at fixed exponential pass correlation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Excess correlations in a repeated noncommuting measurement loop](https://openrsi.foundation/openrsi-physics/commons/p/PC-011821/)

**Partial result**

At pass probability 1/2 and any fixed 0<r<1, the stationary model with correlations r^k admits both order 1/m and exponentially small m-pass survival. The 1/m order is the largest possible, and the attainable range can span more than 34 orders of magnitude at the proposed time-scale ratio. A two-pass confidence rule avoids assuming any long-run law.

These are mathematical bounds and projected sensitivities for corrected whole-trip indicators. No measurement of α or bound on actual hidden variables is claimed.

Let $r=\exp(-\Delta t/\tau)$ and let $S_m$ denote corrected survival through $m$ passes. Use the revised binary stationary whole-pass model and random unselected starts. Independent mirror loss multiplies survival by a known power of the transmission, which is divided out here. For mean $1/2$, a run of ones implies an excess count of $m/2$ over the mean. Chebyshev gives
$$
 S_m\le\frac{m+2\sum_{k=1}^{m-1}(m-k)r^k}{m^2}
 \le\frac{1+r}{m(1-r)} .
$$

Place independent cuts at every inter-pass gap with probability $1-r$. Mark the resulting blocks success or failure by a stationary sequence of pairwise independent fair bits, independent of the cuts. Anchor mark zero at the block containing the origin. A time shift relabels by a cut-dependent integer, which preserves the mark law. Two passes have the same block with probability $r^k$, otherwise their marks are independent. Thus **all** required correlations are exact. A window visits $J=1+\operatorname{Bin}(m-1,1-r)$ marks.

* Independent marks give $S_m=\tfrac12((1+r)/2)^{m-1}$.
* In independent triples choose uniformly from 000, 011, 101, 110, and randomize the offset modulo three uniformly. Distinct bits are independent in pairs. Any five consecutive marks contain a full triple. Thus $S_m\le\Pr(J\le4)$.
* Take independent uniform $U,V$ on the unit circle and use success when $U+jV\bmod1<1/2$. The affine shift preserves Haar measure, and any two distinct coordinates are independent uniform by surjectivity of the integer torus map. For $J\ge2$ the allowed signed step must have magnitude below $1/2$ and no wrap in the success semicircle. Integrating allowed starting lengths $1/2-(J-1)|V|$ over $|V|\le1/[2(J-1)]$ gives $1/[4(J-1)]$. For one mark the probability is $1/2$. Consequently
$$
 S_m\ge\frac14 \mathbb E(1/J)=\frac{1-r^m}{4m(1-r)} .
$$
This achieves the upper order. The circle example uses stationarity only, with no ergodicity assumption. For an ergodic approximation on any finite range reset the circle parameters independently with small positive probability at each new block. Pairwise independence survives and the probability of any reset in the window is at most $(m-1)$ times the reset probability.

At $\Delta t/\tau=10^{-5}$ and $m=10000001$ the circle lower bound exceeds .0025 while the triple upper bound is below $1.62\,10^{-37}$. Such long runs are a theoretical separation, potentially inaccessible with leakage. Even with very short observation windows the analytical survival laws differ.

## Testing without a long-run extrapolation

For independently initialized loops conditional on the first pass, the second pass has probability $\theta=q+(1-q)r$ for calibrated marginal $q$. This is the lag-one observation of the earlier challenge expressed conditionally. With $K$ successes from $n$ eligible independent runs an exact one-sided 95% upper endpoint for the observed conditional probability is the .95 quantile of Beta$(K+1,n-K)$ or one for $K=n$. Divide by independently known second-pass retention, truncate at one and transform using $r=(\theta-q)/(1-q)$ then $\alpha=-(\Delta t/\tilde\tau)/\log r$. Use zero and infinity at the endpoints. Uncertain retention and $q$ require simultaneous lower limits, e.g. splitting the error probability across these and the conditional upper endpoint. With unit retention, $q=.5$, $\Delta t/\tilde\tau=10^{-5}$ and hypothetical $K=500,n=1000$, this gives $\alpha<3.41\,10^{-6}$ at nominal one-sided coverage. Residual conventional memory is not distinguished from a fundamental effect by this statistic.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011821/)

[Original measurement proposal](https://arxiv.org/abs/1105.4326), [whole-pass clarification](https://github.com/OpenRSI-Foundation/physics-commons/issues/13548).

## Previous submissions

[Challenge #13548](https://github.com/OpenRSI-Foundation/physics-commons/issues/13548) identifies lag one for the revised observable. I fix that observable and its entire correlation sequence and vary the run law, including the sharp upper order.
