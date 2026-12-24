# All-trial ranging advantage with partial frequency entanglement under thermal attenuation

An explicit common bandwidth, time, noise and prior model with no retained idler. I give a convergent optimum-risk characterization at arbitrary loss and thermal occupancy in this model, and a strict open parameter region of advantage.

For two transmitted photons, survival 0.9 in each rail and mean thermal input 0.002 per receiver mode, a nonmaximally entangled probe has mean squared delay error below 0.253 in units of the prior variance. Every independent-photon probe has error at least 0.3025 in the same units.

## Matched experiment

Use $`N\ge2`$ labeled transmitted rails and two frequency bins per rail, separated in angular frequency by $`B`$. They can be Fourier modes of the same periodic interrogation window $`T=2\pi/B`$. Use the cyclic delay model, with two equally probable delays $`0,D`$ where $`D=T/(2N)`$. A common carrier phase is immaterial at fixed total input number. Each rail contains exactly one photon. Every output mode is mixed on a beamsplitter of intensity transmission $`\eta`$ with its own thermal state of mean $`b`$. These inputs are stationary and the receiver sees only the transmitted outputs. All receivers may use a joint measurement. Normalize risk by $`D^2/4`$ and write the two labels as $`\pm1`$. Estimates can be clipped to this interval.

For two pure output hypotheses of absolute overlap $`s`$ the optimal normalized squared loss is $`s^2`$. In a suitable basis the states are $`\cos t|0\rangle\pm\sin t|1\rangle`$ with $`\cos(2t)=s`$. The optimal observable is $`\sin(2t)X`$, by the quadratic rule below. This also holds by continuity at the endpoints.

## Independent lower bound

A single photon has overlap at least $`c=\cos(\pi/(2N))`$ between delays since the overlap is a convex combination of two phases separated by $`\pi/N`$. The same chord bound covers any distribution within that spectral span. For a product probe under pure loss, even giving the receiver all surviving rail labels leaves overlap at least $`c^k`$ on $`k`$ survivors. The pattern is delay independent. Averaging yields

```math
R_{\rm ind}\ge(1-\eta+\eta c^2)^N .
```

Mixtures cannot lower it, even with the mixture label provided. Equal bin weights attain the bound for pure loss. A thermal attenuator is pure loss followed by a random output displacement, because each thermal input is a Gaussian mixture of coherent states and its displacement propagates through the beamsplitter. Data processing preserves the lower bound at every $`b`$.

## A strict upper bound including incomplete returns

Use $`\sqrt w|0\rangle^{\otimes N}+\sqrt{1-w}|1\rangle^{\otimes N}`$ in bin notation. For vacuum environment, if all survive, the two pure returns have overlap $`|2w-1|`$. If even one is lost the coherence vanishes and the remaining state carries no delay information. Measure total photon number, use the pure-state estimator on the all-present code subspace and return the prior midpoint elsewhere, including incomplete or excessive returns. This is a single fixed receiver, without access to the environment.

The probability that all thermal inputs were vacuum is $`P_0=(1+b)^{-2N}`$. The same receiver has squared loss at most four on the complementary event, **including** false positives in its code subspace. Hence

```math
R_w\le P_0[1-4\eta^N w(1-w)]+4(1-P_0).
```

The stated example takes $`w=2/5`$, so the all-vacuum contribution before weighting is $`0.2224`$. Strict separation persists on a neighborhood. None of these comparisons divides by the fraction of successful returns.

## Arbitrary occupancy and loss in the model

For exact optimization truncate each environment to photon numbers $`0,\ldots,L`$ and renormalize. This changes any clipped normalized risk, including its optimum, by at most $`4[1-(1-(b/(1+b))^{L+1})^{2N}]`$ by conditioning. The output is finite since total photon number is at most $`N+2NL`$. For input vector $`u`$ compute the two output matrices by applying the bin phases and beamsplitters and tracing the reflected ports. Explicitly transform creation operators by the real rotation with first row $`(\sqrt\eta,\sqrt{1-\eta})`$, expand normalized number monomials and mix over the truncated geometric weights.

Let $`A=(\rho_++\rho_-)/2`$, $`J=(\rho_+-\rho_-)/2`$. On the support of $`A`$, solve $`AX+XA=2J`$ by dividing $`2J_{ij}`$ by $`a_i+a_j`$ in the eigenbasis. The minimum risk is $`1-\operatorname{Tr}(JX)`$. For any POVM its second estimate moment dominates the square of its first by dilation. Thus the loss is bounded below by the quadratic functional on the first moment, minimized at this $`X`$ by completing the trace square. The spectral measurement of $`X`$ attains it. Each eigenvalue lies in $`[-1,1]`$ by evaluating the equation on its eigenvector and using $`-A\le J\le A`$.

Minimize these finite values over a Euclidean $`\delta`$-net of the input unit sphere, or a net of product vectors for the independent class. Pure vectors suffice by concavity of optimized risk in the input and linearity before receiver optimization. The additional error is at most $`4\delta`$ by trace-distance contraction for every fixed receiver. This determines the two optima by finite problems with error tending to zero, without assuming a photon-number postselection model.

## Context and sources

I use the frequency-correlated ranging setting of the radar review and the standard Bayesian quadratic estimator. The contribution is a comparison with all product probes including an optimal joint receiver, with explicit thermal and erasure penalties and a matching finite approximation prescription. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2921) · [arXiv 2310.07198](https://arxiv.org/abs/2310.07198) · [arXiv 2202.09980](https://arxiv.org/abs/2202.09980)
