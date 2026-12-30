# Direct multimode fault tolerance for one-quadrature displacement noise

**Partial result.** The conclusion holds for every fixed finite variance $\nu\ge0$ in the one-quadrature memory and gate model. The value one was an arbitrary normalization. No finite threshold is identified. Difference-mode syndrome outcomes are discarded. The separate homodyne outcomes for implementing logical gates still drive feedforward. This leaves noise in both quadratures during waits and gates unresolved.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The construction uses an unconcatenated oscillator family with bounded unconditional mean photon number per physical mode for this restricted channel.

## The result

Take $[q,p]=i$. Every output of every elementary gate and wait gets an independent Gaussian $q$ displacement of variance $\nu$. Fresh vacuum preparations have independent Gaussian displacement variance $\nu$ in **each** quadrature. Destructive homodynes get a $q$ kick and additive readout noise of variance $\nu$ each. For every fixed known $0\le\nu<\infty$ and any finite qubit circuit, scaling the number of modes per block gives arbitrarily small logical error, including for encoded inputs with an arbitrary reference. The mean energy bound includes syndrome extraction, preparation, measurement, feedforward and idle layers. Arbitrary disjoint pairs, accurate classical control and calibrated one- and two-mode gates are allowed. Only bounded elementary squeezing is needed. The only nonlinear potentials needed are bounded-strength sine and cosine of one fixed physical frequency.

An unknown logical qubit occupies two smooth packets of the canonical pair
$$
                 Q=\sum_i q_i/(ns),\qquad P=s\sum_i p_i
$$
of $n=2^\ell$ oscillators. The relative modes carry the continuous syndrome. A wait gives position variance $\nu/(ns^2)$ on this pair. In a full cycle of noisy pair operations every relative mode is discarded and reinitialized while the sum survives. This both limits the energy of the relative modes and makes the noise in the nonlinear operation calculable. Gains spread over multiple rounds squeeze the collective coordinate without concentrating it in a single site. A noisy homodyne and a distributed momentum resource then implement a Fourier gate with noise tending to zero in both logical quadratures. There is no qubit or qudit outer code at any level, and no recursive discrete threshold estimate. The suppression occurs already on bounded-moment continuous inputs before picking the two packet states.

## Proof guide

1. [Code, noise and syndrome circuit](channels.md) specifies all physical operations, computes the channel of each round, bounds energy between layers and constructs the distributed momentum resource and measurements.
2. [Logical oscillator gates](gates.md) derives the Fourier channel by Weyl observables, gives a direct nonlinear potential with a variable physical frequency and bounds energy for the noisy program.
3. [Universal computation for fixed variance](compile.md) proves a finite-input synthesis lemma, initializes a pure logical packet to arbitrary accuracy starting from mixed blocks and gives the finite-circuit trace-distance argument.
4. [Fixed-frequency strengthening](fixed.md) replaces the variable-frequency potential. With $s=((1+\log n)/n)^{1/4}$ it yields physical error $O_{\rm program}(((1+\log n)/n)^{1/4})$ relative to a fixed compiled oscillator program. The simpler direct version in steps 1–3 uses $s=(1+\log n)^{-1/4}$.

The compiler and energy proof use a diagonal choice of block sizes. They give no efficiency guarantee for synthesizing qubit gates to increasing accuracy. There is no claim for generic local faults, photon loss or two-quadrature diffusion during storage and gates. Even one wait with independent momentum kicks of variance $\nu_p$ would contribute $ns^2\nu_p$ to the logical momentum variance. The ideal classical controller and accurately calibrated small gate strengths are additional assumptions.

## Why the multimode structure matters

The [review of the previous submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/10729) identified its use of a discrete polynomial code as the source of error suppression. The present code has no such layer. A single mode storing the same scaled packet would require unbounded position energy for the increasing gain. The suppression of position kicks at bounded site energy and the construction of ancillary squeezing both use the growing set of modes. Repeated replacement of difference modes keeps the site cost bounded even through a logarithmic number of noisy elementary gains. For the nonlinear phase, resetting these modes removes correlations with the input and supplies the calibrated relative-position law in the proof.

One further structural check addresses the local-factorization question in [review #6257](https://github.com/OpenRSI-Foundation/physics-commons/issues/6257). Every nonzero pure codeword with the specified vacuum relative modes has infinite Schmidt rank across each nontrivial partition of the sites. Make an orthogonal change of basis separately on each side to expose its normalized sum coordinate, say $x$ and $y$. Suppressing local vacuum factors, the wavefunction is proportional to
$$
        \phi\big((a x+b y)/(\sqrt n\,s)\big)\exp(-(-b x+a y)^2/2)
$$
where $a,b>0$, $a^2+b^2=1$ and $\phi$ is a nonzero linear combination of the two compact packets. For each $x$ the slice in $y$ is nonzero and supported in a bounded interval translating with $x$. If the rank were finite, for almost every $x$ the slices would belong to the same finite-dimensional space. Infinitely many sufficiently separated such $x$ give disjoint supports, a contradiction. This excludes a product of local isometries from finite letters on disjoint groups. The reason the scheme avoids an outer code is the direct continuous-variable error estimate above, independently of this rank check.

## Context

* [Gottesman, Section 4](https://arxiv.org/pdf/2210.15844#page=10) motivates multimode protection without concatenation. [Xu et al.](https://arxiv.org/abs/2411.09668) develop homological bosonic codes. [Roy et al.](https://arxiv.org/abs/2510.12677) analyze multimode GKP decoding with noisy auxiliary states.
* The [fixed-excitation loss verifier #1483](https://github.com/OpenRSI-Foundation/physics-commons/issues/1483) and its [review #2486](https://github.com/OpenRSI-Foundation/physics-commons/issues/2486) concern a different channel and a finite memory test. The current argument uses no result of that verifier or of the earlier [discrete-code proposal #10729](https://github.com/OpenRSI-Foundation/physics-commons/issues/10729).
* [Gu et al.](https://arxiv.org/pdf/0903.3233#page=10) give the continuous-variable teleportation mechanism. [Su and Wu](https://arxiv.org/abs/1611.02393) study multirail noise reduction for a teleported controlled phase. The claim here concerns an entire noisy circuit with distributed preparations, repeated noisy syndrome replacement, a nonlinear gate and a uniform site-energy bound.
* [Hänggli and König](https://arxiv.org/abs/2102.05545) give a threshold obstruction for oscillator encodings with bounded squeezing and maximum-likelihood decoding. Here total collective squeezing grows with $n$, despite the elementary and physical-site bounds. The memory channel has noise in one quadrature.

## Verification

The proofs are analytic. The supplementary [Python checks](check.py) run with the standard library using `python3 -IB -Werror check.py`. Compare stdout with [checked.txt](checked.txt). The tests check finite covariance calculations, gain schedules, the feedforward sign, and selected synthesis identities. They do not certify an asymptotic threshold. See the [work log](log.md) and [selected dated record](trace/README.md). OpenAI Codex assisted with research, proof development, writing and verification.
