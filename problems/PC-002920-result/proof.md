# Finite-reference two-tone ranging beats a Bayesian bound for every coherent receiver

A specified pure-loss delay channel, finite observation budget and short ambiguity interval with all outcomes included.

At 80 percent signal and reference transmission a split squeezed probe has mean squared delay risk at most 0.69 times a lower bound for coherent probes, even allowing their optimal joint measurement. The comparison uses 100 interrogations and counts squeezing photons.

## Channel and resources

Use frequency bins $`\omega/2,\omega`$ over a common period-matched observation window with cyclic delay. Each undergoes vacuum attenuation of power transmission $`\eta`$ and phase $`-f_j\theta`$, with $`f=(1/2,1)`$ and $`\theta=\omega\tau`$ measured from a known return center. Use $`m=100`$ independent shots of the same duration. The prior is $`\cos^2(\pi\theta/(2w))/w`$ on $`[-w,w]`$. Each shot has transmitted energy $`3N\hbar\omega/4`$, $`N=100`$, and two phase-locked stored coherent local oscillators of $`R/2`$ photons apiece, $`R=10^5`$, stored with efficiency 0.8.

For any coherent input in this band the received phase Fisher information per shot is at most $`4\eta\sum_j f_j^2 n_j\le 3\eta N`$. Indeed the squared coherent-state overlap for increment $`d\theta`$ is $`1-\eta\sum_j f_j^2 n_j\,d\theta^2+o(d\theta^2)`$, bounding classical information by fidelity monotonicity. A parameter-independent reference cannot increase this bound. It adds over shots even for collective readout of the product, or conditionally for adaptive classical choices. The prior score has squared mean norm $`\pi^2/w^2`$. Integration by parts gives expected product of estimation error with joint score equal to one (boundary density zero). Cauchy therefore lower bounds Bayesian MSE even for biased estimators by

```math
L=(3m\eta N+\pi^2/w^2)^{-1}.
```


## Preparation and receiver

Squeeze the phase quadrature of the symmetric mode to variance $`1/4`$ in vacuum units, then displace by $`\sqrt{N-9/16}`$ real, leaving the antisymmetric mode in vacuum. This uses $`\sinh^2(\log 2)=9/16`$ squeezing photons. A balanced frequency mixer produces the bins. Their pure joint state is entangled because a single marginal has covariance determinant $`(1+4)(1+1/4)/4>1`$. Each bin has $`N/2`$ photons on average.

Read each bin by balanced photon-number difference against its own phase reference. Divide by the received oscillator amplitude and sum with weights $`-1/\sqrt2`$. The resulting $`Y`$ has mean

```math
g(\theta)=2\sqrt{\eta(N-9/16)}\,(\sin(\theta/2)+\sin\theta)/2.
```

For $`0<w<\pi/2`$ its derivative exceeds or equals $`D=2\sqrt{\eta(N-9/16)}(3/4)\cos w`$. The measured quadrature overlaps the original squeezed and antisqueezed quadratures by the mean cosine and mean sine up to signs. All orthogonal components and loss ports are vacuum. Thus

```math
\operatorname{Var}Y\le V=1+\eta[-(3/4)\cos^2w+3w^2]+\eta N/(0.8R).
```

For the last term, writing the oscillator operator as amplitude plus an independent vacuum fluctuation shows that normalized difference noise adds the received bin photon number divided by its oscillator photon number. The two added noises have zero cross covariance even for entangled signals.

Project the sample mean onto $`g([-w,w])`$ and apply $`g^{-1}`$. Projection is nonexpansive and inverse slope is bounded by $`1/D`$. Thus even pointwise MSE is at most $`V/(mD^2)`$. Every pair $`(w,\eta)`$ with this expression below $`L`$ certifies advantage. In particular at $`w=0.04,\eta=0.8`$ the ratio is below 0.69. No bins are postselected. Both risks scale by $`\omega^{-2}`$ for delay and by an additional $`c^2/4`$ for range.

## Context and sources

The review 2310.07198 motivates alternatives to NOON ranging. The contribution is a finite-budget inequality combining a two-frequency entangled transmitter, finite oscillator photon noise, a clipped nonlinear estimator and a prior-information lower bound.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2920) · [arXiv 2310.07198](https://arxiv.org/abs/2310.07198)
