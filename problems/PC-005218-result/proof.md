# A reflected Ehrenfest maximum gives the stationary sandpile Gumbel law

Independent uniform destinations including self-loops and the sink, with the count taken at stationary drive epochs.

Write $`d=\tfrac12\sqrt{n\log(n/(2\pi))}`$ and $`a=n/(4d)`$ for $`n>2\pi`$. Then $`(\Xi_n-n/2-d)/a`$ converges to standard Gumbel. The exact finite-size law is the supremum of a stationary Ehrenfest chain minus an independent unit-rate Poisson process in continuous time.

## From stabilization to an exact maximum

For smaller $`n`$ take center zero and scale one. Hold one bit per bulk vertex and a queue of undelivered particles. At a bulk delivery flip the bit. If it was one, append two particles to the queue. The other destination is the sink. This is a legal deferred sampling of independent toppling destinations. Indeed one may process incoming balls sequentially, pairing every second one at each site with its waiting predecessor. Processing the two outputs of a pair at different times gives the same pairing counts after stabilization. Equivalently use stacks of destination pairs per site, executing the toppling as soon as the pair forms and delaying its outputs. Stabilization is almost sure since a run of sink deliveries empties any bounded queue.

When empty, insert one pending ball. Give even that ball a uniform destination among all $`n+1`$ vertices. This only adds a state-independent holding probability $`1/(n+1)`$ to the chain at drive epochs. Observe just before each delivery **after** any insertion. Write $`X`$ for the sum of bits and $`U`$ for bits plus queue. With $`S`$ the next sink indicator and $`D`$ the indicator of inserting after that delivery,

```math
U'=U-S+D=\max(U-S,X'+1).
```

The stationary version has $`U\le n+1`$ and autonomous bit process with uniform stationary law. The backwards marks in stationarity can be generated from independent uniform choices and the current uniform bits, since each choice acts by a permutation on bits. Iteration therefore gives

```math
U-1\ \overset{d}=\ \sup_{j\ge0}(X_{-j}-\text{number of sinks in the last }j\text{ deliveries}).
```

The initial term dies since sinks accumulate. This also constructs the joint stationary version.

Sampling at drives matters. Across the cut between $`k`$ and $`k+1`$ count first the downward move due to a sink and then the upward move due to insertion, including two crossings in one step. Stationarity gives

```math
P(D=1,X'=k)=P(U=k+1,S=1)=P(U=k+1)/(n+1).
```

Thus conditioning on insertion gives exactly the law of $`U-1`$. The embedded stationary drive chain has the stipulated unique stationary law, also seen by paths to the empty state via additions to occupied sites and sink pairs, then to any chosen subset. Running independent clocks of rate one per destination in reverse time now gives

```math
\Xi_n\ \overset d=\ \sup_{t\ge0}(X(t)-N(t)),
```

where $`N`$ is an independent unit Poisson process and $`X`$ has rates $`i\to i+1`$ of $`n-i`$, $`i\to i-1`$ of $`i`$, with stationary weights $`\pi_i=2^{-n}\binom ni`$.

## Exact excursion rate

Let $`h=\lfloor n/2\rfloor`$. From the first visit to $`h`$, use independent cycles from entrance at $`h`$ to the next entrance after leaving. Include the initial holding time. Mean cycle time is $`\mu=1/(n\pi_h)`$ by stationary entrance flux. If $`Y`$ is the maximum in one cycle and $`b>h`$ is integral, then

```math
r(b)=P(Y\ge b)/\mu=\left[\sum_{i=h}^{b-1}\frac1{(n-i)\pi_i}\right]^{-1}.
```

Indeed the hitting probability from $`h+1`$ solves the harmonic recurrence with boundary data zero and one. Its successive differences are proportional to the summands. Multiply the first difference by the probability $`(n-h)/n`$ of leaving upwards and divide by $`\mu`$.

Uniformly for $`d/2\le u=b-n/2\le C d`$ with any fixed $`C>1`$,

```math
r(b)=(1+o(1))\,2u\sqrt{2/(\pi n)}\,e^{-2u^2/n}.
```

Stirling gives the indicated Gaussian approximation to $`\pi_b`$ with relative error $`o(1)`$ since $`u^4/n^3=o(1)`$. For clarity, the summands $`w_i`$ satisfy $`w_{i-1}/w_i=(n-i)/i`$. Within $`K n/(4u)`$ steps below the last summand their ratios to that last term are $`\exp(-4u j/n+o(1))`$ at depth $`j`$ for fixed $`K`$, by summing logarithms. Down to depth $`u/2`$ the ratios are bounded by $`\exp(-cuj/n)`$ for a fixed $`c>0`$, and the remaining $`O(u)`$ terms are at most $`O(e^{-c'u^2/n})`$ times the last by monotonicity. Hence the sum is asymptotic to $`w_{b-1}n/(4u)`$, with $`w_{b-1}=1/(b\pi_b)`$.

## Replacing the two clocks

Take $`T=10d`$, so $`T=o(a^2)`$. Uniform mean hitting time of $`h`$ is $`O(\log n)`$. Indeed the mean time down one level from $`i>h`$ is $`\sum_{l\ge i}\pi_l/(i\pi_i)`$ by the first-step recurrence, bounded by $`O(1/(i-h))`$ via geometric comparison of binomial ratios. The lower side follows by reflection with the same estimate. For a cycle of duration $`V`$ this gives $`E V^2=O(\mu\log n)`$ by integrating twice the expected remaining time over the cycle, allowing also the initial holding phase.

The first hitting time is therefore $`o_P(a)`$. The probability of crossing $`b=\lfloor n/2+d+ax\rfloor+1`$ before that hit is $`o(1)`$ for fixed real $`x`$. The stationary start is within $`d/2`$ of the mean with probability tending to one, and from there the harmonic formula bounds an upward escape before $`h`$ by the ratio of the partial resistance sum up to the starting level to the full sum, tending to zero by the same tail estimate.

For $`J=\lceil 2T/\mu\rceil`$, the maximal error of the first $`J+1`$ cycle start times relative to $`j\mu`$ ($`j=0,\ldots,J`$) is $`o_P(a)`$ by the independent-sum maximal inequality, since $`T\log n=o(a^2)`$. Also $`\sup_{t\le3T}|N(t)-t|=o_P(a)`$ by the martingale maximal inequality. Thus throughout each of the first $`J`$ cycles the sink count differs from $`j\mu`$ by at most $`\epsilon a`$ with probability tending to one, simultaneously, for every fixed $`\epsilon>0`$. No independence between lengths and maxima was used.

Crossings after $`T`$ have probability $`o(1)`$. Except on a negligible event $`N(T)\ge T/2`$. In the embedded marked chain starting at time $`T`$, each successive sink interval including its start has mean $`n+1`$ observed positions before its terminating sink. Conditional on the sink schedule each position still has stationary binomial law. A union bound gives at most

```math
(n+1)\sum_{l\ge0}P_{\pi}(X\ge b+\lfloor T/2\rfloor+l)=o(1)
```

by the binomial bound $`\exp(-2u^2/n)`$ and at most $`n+1`$ nonzero terms. The first $`J`$ cycles cover up to $`T`$ after the initial segment with high probability.

## The constant

It remains to sandwich the no-crossing probability by independent products with thresholds $`\lceil b+j\mu\pm\epsilon a\rceil`$, up to $`o(1)`$. For either choice set $`z=x\pm\epsilon`$. The sum of the cycle exceedance probabilities tends to

```math
\lim_n \int_0^{2T}2(d+az+t)\sqrt{2/(\pi n)}\,e^{-2(d+az+t)^2/n}\,dt
=\lim_n\sqrt{n/(2\pi)}\,e^{-2(d+az)^2/n}=e^{-z}.
```

The uniform excursion estimate applies over this whole interval, rounding costs a uniform relative $`o(1)`$, and the decreasing integrand gives a Riemann error at most its initial value times $`\mu`$. Each individual probability is $`o(1)`$, so the products tend to $`\exp(-e^{-z})`$. Sending $`\epsilon`$ to zero proves the claim.

## Additional derivation, 25 December 2026

### Sampling the mass and calibrating the clock

A useful falsification is a single nonsink site. Let the sink have weight $`\lambda>0`$ and each bulk site weight one. Topple two balls independently. Starting full and driving, the conditional probability of emptying is $`q^2/(1-(1-q)^2)`$, $`q=\lambda/(1+\lambda)`$, by summing repeats in which both return. Starting empty, the drive fills the site. Thus the stationary mean is $`(\lambda+2)/(2\lambda+2)`$. The independent bit process gives $`1/2`$ at an ordinary observation. It cannot be used as the answer at a drive. The running maximum instead gives $`1/2+1/(2(1+\lambda))`$ by a race of two clocks when the starting bit is empty. The recorded tests give $`5/6,3/4,2/3`$ at the three sink weights.

The excess of **total** mass over stable bits is the number of pending arrivals. Its lower barrier after inserting the next drive is one. Expanding the maximum recursion backwards isolates a moving upper excursion of the bits. For the change of observation times count a sink decrement and an insertion separately even when the net change vanishes. The crossing flux factor is now $`\lambda/(n+\lambda)`$ on every level, so it cancels upon conditioning. This proves the same maximum law with an independent rate-$`\lambda`$ penalty. The new exact tests solve both finite systems for three different weights.

There is a second potential error. Counting visits to a high level overcounts one excursion many times. Across the interval from the center to that level solve the harmonic equation in differences. Reversibility makes the product of a difference and its edge conductance constant. Normalization gives the inverse resistance in the proof and fixes the prefactor of the exceedance intensity.

**Extension.** For any fixed $`\lambda>0`$, use
$`d_\lambda=\tfrac12\sqrt{n\log(n/(2\pi\lambda^2))}`$ and $`a_\lambda=n/(4d_\lambda)`$ for large $`n`$. The cycle law is unchanged. Use $`T=10d_\lambda/\lambda`$, $`J=\lceil 2T/\mu\rceil`$. In the clock bounds replace the Poisson compensator by $`\lambda t`$, and the deterministic cycle penalty by $`\lambda j\mu`$. The variance bounds still give errors $`o_P(a_\lambda)`$ at fixed rate. The late tail starts with at least $`5d_\lambda`$ sink events up to integer rounding with high probability, and the mean number of marks per sink interval is $`(n+\lambda)/\lambda`$. Thus the same union estimate applies. Changing variables in the intensity integral introduces $`1/\lambda`$, giving
$`\lambda^{-1}\sqrt{n/(2\pi)}\exp[-2(d_\lambda+a_\lambda z)^2/n]\to e^{-z}`$.
This gives the same standard Gumbel law and recovers the proposed constant at unit sink weight. No uniformity in a vanishing sink rate is asserted.

## Context and sources

Campailla and Forien established the half-density law and introduced an active-particle representation (2507.01572). The complete-graph activated random walk paper 2604.04747 raises the Gumbel question for this different toppling rule. I use a drive-epoch level-crossing identity and independent excursion maxima to obtain the fluctuations and constant for the stochastic sandpile. I found no earlier Commons answer.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5218) · [arXiv 2507.01572](https://arxiv.org/abs/2507.01572) · [arXiv 2604.04747](https://arxiv.org/abs/2604.04747)
