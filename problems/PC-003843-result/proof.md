# Local bang-bang excitation is optimal to every algebraic order at weak fixed-phase drive

A uniform small-drive theorem for the allowed case of pure heterodyne monitoring, including existence of the bang-bang limiting mean.

At $`\kappa=0`$ and $`a=u_{\max}/\gamma`$ the local value and the supremum both equal $`a^2/(1+2a^2)+O_N(a^N)`$ for every N as a tends to zero. A possible advantage over the local law is smaller than any power. The comparison permits arbitrary adapted bounded drives.

## Coordinates and time averages

Use decay-time units, $`p=(1+z)/2`$, Bloch abscissa x and normalized control $`|u|\le a`$. At zero homodyne strength purity gives $`x^2+y^2=4p(1-p)`$. Substitution in the specified filter gives

```math
b_p=-p-ux/2,\quad b_x=-x/2+u(2p-1),\quad
c_{pp}=2p^3(1-p),\quad c_{xx}=2p^2(1-x^2),
```

where c denotes instantaneous covariance. Indeed the x noise components are $`(2p-x^2,-xy)/\sqrt2`$. Write brackets for expected Cesàro averages on a subsequence tending to infinite time, extracting further subsequences for bounded integrands as needed. Every bounded smooth test has zero averaged drift. In particular $`P=\langle p\rangle\le a\langle|x|\rangle/2`$. A limiting mean agrees with every such average.

## A uniform tail estimate

For any positive integer r choose a primitive with derivative $`p^{r-1}\exp(-r^2p)`$. Its drift is bounded above by

```math
p^{r-1}e^{-r^2p}\left[-p+a\sqrt p+p^2(1-p)(r-1-r^2p)\right].
```

Since $`p(1-p)(r-1-r^2p)\le1/4`$, Young's inequality gives $`\langle p^r\rangle\le C_r a^{2r}`$ (absorb $`a p^{r-1/2}`$ into half the negative term plus $`C_r a^{2r}`$, then use the positive lower bound on the exponential). Thus the time-averaged probability of $`p>a^{3/2}`$ is $`O_r(a^{r/2})`$ uniformly over policies. This argument concerns averages, so it requires neither ergodicity of competitors nor a rate of convergence to steady state.

## An almost sharp verification function

Fix an integer $`k\ge2`$ and let $`f'(x)=\operatorname{sgn}(x)d`$ with $`d=1-(1-|x|/a)_+^k`$. This gives a bounded $`C^2`$ test on the physical interval. Put $`w=1-d`$. Multiplying its drift identity by two gives

```math
\langle |x|\rangle\le 2a(1-2P)+
\left\langle w(|x|-2a(1-2p))+8a\mathbf1_{p>1/2}
+(2k/a)p^2 w^{1-1/k}\right\rangle.
```

Here maximizing the control term introduces $`|1-2p|`$, bounded by $`1-2p+4\mathbf1_{p>1/2}`$. Where $`p\le a^{3/2}`$ and a is small, the first term on the right inside brackets is bounded by $`-aw/2`$ since w vanishes for $`|x|\ge a`$. Combining with curvature costs at most

```math
\sup_{w\ge0}[-aw/2+2ka^2 w^{1-1/k}]=O_k(a^{k+1}).
```

On the complement bound the integrand by $`O_k(1/a)`$ and apply the tail estimate with arbitrarily large r. Substitution in $`P\le a\langle|x|\rangle/2`$ proves the all-orders upper bound.

For the local sign law, Tanaka's formula instead gives $`\langle |x|\rangle\ge 2a(1-2P)`$ since local time is nonnegative. The tie set has zero occupation away from the ground by $`c_{xx}`$, and the ground is inaccessible as shown next. The p equation is now equality, giving $`P\ge a^2/(1+2a^2)`$.

## Why the local mean exists

Here are details to handle the discontinuity. Starting at $`p>0`$, the local drift of p is at least $`-p`$. For $`\log p`$ the extra Itô drift is $`-p(1-p)`$ and the noise variance is $`2p(1-p)`$. Stopping therefore excludes hitting zero in finite time. On the sphere the full covariance is $`2p^2(I-rr^\top)`$ for Bloch vector r by direct multiplication of the two noise columns. Stereographic coordinates $`(x,y)/(1+z)`$ turn it into constant planar covariance $`I/2`$, because the conformal factor of the coordinate map is $`1/(1+z)`$. The drift is locally bounded and measurable. Stopped Girsanov comparison with Brownian motion gives weak uniqueness and a Markov law, with no explosion by the log estimate.

For fixed $`a>0`$ take $`h>0`$ so small that $`a(1-2h)-\sqrt h\ge a/2`$ and $`4\sqrt h/a<1/2`$. Before hitting $`p\ge h`$, the drift of $`|x|`$ excluding positive local time is at least $`a/2`$ almost everywhere. Stopping at that hit or time one, $`|x|\le2\sqrt h`$ for starts below h, so the hit occurs by one with probability at least one half. Starts above h count as immediate hits.

From that compact cap and over any remaining duration in $`[1,2]`$, the planar transition probability into any subset E of a fixed unit disk is at least $`c\,\nu(E)^2`$ for uniform disk probability $`\nu`$ and some $`c>0`$. Indeed stop on a larger disk containing the cap and unit disk strictly inside. Brownian endpoint density has a positive uniform minimum there for endpoints in the unit disk and a Brownian bridge stays inside with uniformly positive probability by comparison to a tube about the straight segment. Cauchy-Schwarz under the drifted law and the bounded second moment of the stopped inverse Girsanov density give the squared lower bound. By the strong Markov property the time-two kernel satisfies this bound with half the constant from every initial point. For every event either it or its complement has disk mass at least one half. Thus pairwise total variation of transition laws is uniformly below one. The resulting strict contraction has a unique invariant probability by completeness, with convergence at multiples of two. Semigroup commutation makes it invariant at every time and gives convergence in continuous time. This supplies the limiting mean needed for the comparison.

## Context and sources

The feedback problem and local prescription are motivated by 2503.19151. The new comparison combines high population moment estimates with a flat cutoff in the absolute-value verification function. Ordinary smoothing with fixed curvature loses the all-orders conclusion.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3843) · [arXiv 2503.19151](https://arxiv.org/abs/2503.19151)
