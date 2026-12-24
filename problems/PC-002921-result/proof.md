# Closed all-trial risk for an entangled two-bin receiver under thermal loss

A binary prior with calibrated separation and one photon per rail. I evaluate an explicit entangled receiver at every loss and occupancy and compare with a lower bound for independent inputs.

For two rails with transmission 0.9 and bath occupancy 0.002 the balanced bin state gives normalized risk below 0.20, against at least 0.3025 for independent photons. The new risk formula is minimized within the family by maximal entanglement. Nonmaximal examples also beat the product bound.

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

## Finite approximation recipe for the optimal risks

For exact optimization truncate each environment to photon numbers $`0,\ldots,L`$ and renormalize. This changes any clipped normalized risk, including its optimum, by at most $`4[1-(1-(b/(1+b))^{L+1})^{2N}]`$ by conditioning. The output is finite since total photon number is at most $`N+2NL`$. For input vector $`u`$ compute the two output matrices by applying the bin phases and beamsplitters and tracing the reflected ports. Explicitly transform creation operators by the real rotation with first row $`(\sqrt\eta,\sqrt{1-\eta})`$, expand normalized number monomials and mix over the truncated geometric weights.

Let $`A=(\rho_++\rho_-)/2`$, $`J=(\rho_+-\rho_-)/2`$. On the support of $`A`$, solve $`AX+XA=2J`$ by dividing $`2J_{ij}`$ by $`a_i+a_j`$ in the eigenbasis. The minimum risk is $`1-\operatorname{Tr}(JX)`$. For any POVM its second estimate moment dominates the square of its first by dilation. Thus the loss is bounded below by the quadratic functional on the first moment, minimized at this $`X`$ by completing the trace square. The spectral measurement of $`X`$ attains it. Each eigenvalue lies in $`[-1,1]`$ by evaluating the equation on its eigenvector and using $`-A\le J\le A`$.

Minimize these finite values over a Euclidean $`\delta`$-net of the input unit sphere, or a net of product vectors for the independent class. Pure vectors suffice by concavity of optimized risk in the input and linearity before receiver optimization. The additional error is at most $`4\delta`$ by trace-distance contraction for every fixed receiver. This determines the two optima by finite problems with error tending to zero, without assuming a photon-number postselection model.

## Exact output-block calculation for arbitrary thermal occupancy

Put $`t=(1-\eta)b`$, $`G=1+t`$, $`\lambda=\eta/G`$. Use pure attenuation $`\lambda`$ followed by a vacuum idler quantum-limited amplifier of gain $`G`$. To verify the factorization, in the convention where vacuum characteristic function is $`e^{-|z|^2/2}`$ the combined Weyl argument is $`\sqrt{\eta}z`$ and the noise exponent coefficient multiplying $`-|z|^2/2`$ is $`G(1-\lambda)+G-1=(1-\eta)(2b+1)`$. These uniquely specify the channel by Weyl inversion.

The amplifier sends input number $`n`$ and idler vacuum to a superposition with amplitudes $`\sqrt{\binom{n+j}j}\,t^{j/2}G^{-(n+j+1)/2}`$ on $`|n+j,j\rangle`$. This follows by expanding the two-mode squeezed vacuum geometric series for $`n=0`$ and applying the transformed creation operator $`n`$ times (with the minus sign on the idler annihilator in the inverse transformation). In particular the output probabilities of zero and one for vacuum input are $`1/G,t/G^2`$. For single-photon input after the two stages these probabilities are $`(1-\lambda)/G,[\lambda+(1-\lambda)t]/G^2`$. The matrix element of the channel on $`|1\rangle\langle0|`$ between one and zero is $`\sqrt\lambda/G^{3/2}`$, directly from the common zero-idler term.

For one rail with one photon in a specified bin, let $`A`$ be the probability of exactly that pattern, $`B`$ of the opposite pattern, and $`C`$ the retained off-diagonal coefficient between the two patterns. Independence gives

```math
A=[\lambda+(1-\lambda)t]/G^3,\quad B=(1-\lambda)t/G^3,\quad C=\lambda/G^3=A-B.
```

For $`N`$ rails project at the receiver onto the two-dimensional code with all photons in one bin or all in the other. The unnormalized block has trace $`S=A^N+B^N`$ for either delay, common diagonal entries, and opposite real off-diagonal elements $`\pm z`$, $`z=\sqrt{w(1-w)}C^N`$. Phase covariance prevents other terms from feeding these coherences. Measure Pauli X on that block and report the signed result times $`2z/S`$ (choose the sign to agree with the labels). Return zero outside the block. The squared-loss risk across all trials is exactly

```math
R_{\rm block}=1-4w(1-w)C^{2N}/S.
```

Indeed the signed X correlation before rescaling is $`2z`$, while its second moment is $`S`$. Set the risk to one if $`S=0`$. The optimum within this prescription is $`w=1/2`$, including when pure loss makes this the original pure-state optimum. No strict preference for nonmaximal entanglement follows. A sufficient explicit advantage region for any $`N,\eta,b,w`$ is $`4w(1-w)C^{2N}>(1-(1-\eta+\eta c^2)^N)S`$ with $`S>0`$. This receiver uses the stated binary delay spacing, and does not optimize over every delay or every joint receiver.

## Context and sources

In response to the [review of #6623](https://github.com/OpenRSI-Foundation/physics-commons/issues/6623), I give an explicit thermal-channel calculation beyond the vacuum-event bound and correct the entanglement comparison. I use the frequency-correlated ranging setting of the radar review and the standard Bayesian quadratic estimator. The contribution is a comparison with all product probes including an optimal joint receiver, with explicit thermal and erasure penalties and a matching finite approximation prescription.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2921) · [arXiv 2310.07198](https://arxiv.org/abs/2310.07198) · [arXiv 2202.09980](https://arxiv.org/abs/2202.09980)
