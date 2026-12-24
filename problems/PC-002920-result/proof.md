# A finite-reference squeezing advantage and its certified delay and transmission window

A synchronized pure-loss model at finite energy with known reflection phase, a compact prior and all outcomes. I give an explicit advantage window and identify examples outside the certificate.

With 100 shots the split squeezed probe beats the coherent lower bound throughout the rectangle 0.04 to 0.10 in normalized half-width and 0.8 to 1 in transmission. At the first corner a single high-frequency squeezed probe already certifies a ratio below 0.52.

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

## Uniform window and limits of the certificate

Write $`\mathcal R=(1-\tfrac34\eta\cos^2w+3\eta w^2+\eta N/(0.8R))(3m\eta N+\pi^2/w^2)/(mD^2)`$. The two-tone test succeeds exactly where this upper certificate is below one. Put $`c=1-0.10^2/2`$. Throughout $`0.04\le w\le0.10`$, $`0.8\le\eta\le1`$, bound the parenthesized variance by $`V_*=1-0.75(0.8)c^2+0.03+N/(0.8R)`$. Cancel $`\eta`$ in the denominator, then

```math
\mathcal R\le\frac{V_*[3m N+10/(0.8\cdot0.04^2)]}{4m(N-9/16)(3c/4)^2}<0.76.
```

In the other direction

```math
\mathcal R\ge(1-0.75\eta)\frac43\left(1+\frac9{3m\eta Nw^2}\right).
```

This exceeds one for $`(w,\eta)=(0.04,0.25),(0.04,0.50),(0.015,0.8)`$. Those points are inconclusive for the actual advantage.

## Source of the gain

Caves (1981) introduced squeezing in interferometric noise reduction. Demkowicz-Dobrzański, Banaszek and Schnabel analyze the fundamental loss-dependent interferometric bound. The finite prior, shot count, reference noise and bandwidth comparison here give a specific ranging guarantee in this established setting. For a direct ablation put all energy in the $`\omega`$ mode, with $`n=3N/4`$ photons on average and the same squeezing. Leave the other mode in vacuum. Use only its high-frequency oscillator with the same $`R/2`$ allocation. The unsplit version of the same homodyne calculation gives

```math
D_1=2\sqrt{\eta(n-9/16)}\cos w,\qquad V_1=1+\eta[-(3/4)\cos^2w+3w^2]+2\eta n/(0.8R).
```

It has the same coherent comparator and at $`w=0.04,\eta=0.8`$ gives $`V_1/(mD_1^2 L)<0.52`$. Thus an unentangled frequency allocation already suffices. Neither the single-mode nor the split-mode bound ranks the true optimized risks of the two probes.

## Context and sources

In response to the [review of #6635](https://github.com/OpenRSI-Foundation/physics-commons/issues/6635), I compare with a single-mode transmitter and the squeezing literature, and give uniform bounds over a rectangle. The review 2310.07198 motivates alternatives to NOON ranging. The contribution is a finite-budget inequality combining a two-frequency entangled transmitter, finite oscillator photon noise, a clipped nonlinear estimator and a prior-information lower bound.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2920) · [arXiv 2310.07198](https://arxiv.org/abs/2310.07198) · [Source 2](https://link.aps.org/doi/10.1103/PhysRevD.23.1693) · [arXiv 1305.7268](https://arxiv.org/abs/1305.7268)
