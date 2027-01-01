# PC-3925 · A distance and time criterion for short-range coarsening with unscreened elastic kicks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Reconciling long-range elastoplastic facilitation with short-range subdiffusive domain coarsening near T_g](https://openrsi.foundation/openrsi-physics/commons/p/PC-003925/)

**Partial result**

A kick proportional to r^(−d) gives a daughter probability proportional to r^(−d b) if the small-kick response has power b. For independent opportunities b>2 yields a compact front in generation time. A renewal barrier distribution then gives z=E₀/(kBT), with explicit conditions under which accumulation of weak kicks would invalidate the reduction.

This gives an experimentally distinguishable mechanism. The local coincidence exponent, renewal clock and absence of long stress memory have not been established in the atomistic trajectories.

## Convert a stress to a probability before truncating it

Here is a sufficient mechanism with two independent measurable exponents. Take a block on the scale of a rearrangement. For an isolated favourable pulse of amplitude $u$, let a susceptible local mode cross its stability threshold with probability $F(u)\sim C u^{1+\theta}$. Suppose an irreversible overlap change requires $q$ independent such releases during the same short pulse. With an angular projection $G$ of the elastic kick, the transmitted probability is
$$
 p(r)=\mathbb E F(A G_+ r^{-d})^q
 \sim C^q A^b\mathbb E G_+^b\,r^{-db},\qquad b=q(1+\theta).
$$
Here $G$ is bounded with nonzero positive part and averaged over orientation. More generally measure the *joint* threshold exponent $b$ directly. Single-mode decorrelation can remain long ranged even if collective irreversible events are short ranged.

Consider an explicit closure on $\mathbb Z^d$. Each pair is tested independently once, at first contact with the relaxed set. All nearest neighbours are accessible and longer pairs have the above probabilities. A step activates all newly accessible sites from the previous step. This is precisely breadth-first growth on independent bonds. It describes an already nucleated domain before impingement. It assumes a pulse is forgotten if it fails, no independent nucleation inside the window and saturation of the local facilitation probability. The angular average here is a pair average, with no common orientation correlations retained across targets.

### Spatial result

For $b>2$ the rescaled sets of relaxed sites converge almost surely to a deterministic convex norm ball in generation time. Indeed Berger's Theorem 1 gives a strictly positive almost-sure lower limit for graph distance from zero divided by Euclidean radius. Nearest-neighbour travel gives the converse bound by the lattice one-norm. For any integer direction $v$, the distances $D(mv,nv)$ are integrable stationary subadditive increments under an ergodic translation for $v\ne0$. Kingman's theorem gives a deterministic limit of $D(0,nv)/n$. Simultaneously in countably many directions it extends by homogeneity and the one-norm Lipschitz bound to a positive norm (use stationarity and expectation for the triangle inequality). A finite rational net and the same Lipschitz bound give uniform convergence on bounded scaled sets. The lower limit bound excludes outliers outside a bounded scaled set. Thus even the outer radius and the radius from relaxed volume grow linearly in step number. The theorem concerns macroscopic compactness, allowing microscopic islands.

An elementary complementary test is the number of bonds from a ball of radius $R$ to a shell at radii $3R$ to $4R$. Its mean scales as $R^{d(2-b)}$. Independence makes the probability of any such connection tend to one for $b<2$ and stay bounded away from zero at equality. For $b>2$ even the entire outside beyond $3R$ gives a vanishing upper bound of that order. A finite second moment of the displacement of a single daughter is a different test. For example $\theta=0.4$ and $q=1$ fail the domain test, while $q=2$ gives $b=2.8$ and the two-dimensional probability bound falls as $R^{-1.6}$.

### Converting steps into time

For a concrete slow clock let the leading cooperative rearrangement unlock one more generation throughout a correlated domain, with independent barriers of exponential mean $E_0$. A fast cascade within each generation is taken instantaneous. A single generation waits $W=\tau_0\exp(E/k_BT)$, so $\Pr(W>t)=(t/\tau_0)^{-\alpha}$ above $\tau_0$, $\alpha=k_BT/E_0$. For $0<\alpha<1$, the small-$s$ Laplace deficit is $\Gamma(1-\alpha)(s\tau_0)^\alpha$ to leading order by integration of the tail. The transform of the sum of $n$ waits at $s/n^{1/\alpha}$ therefore converges to that of a positive stable law. Inverting the event that the sum is below $t$ gives fixed nontrivial quantiles of the generation count proportional to $(t/\tau_0)^\alpha$. Independence and the shape result give
$$
 R_{\rm typical}(t)\asymp (t/\tau_0)^{1/z},\qquad z=E_0/(k_BT).
$$
In particular $E_0>2k_BT$ gives subdiffusive growth. The shared bottleneck is essential in this example. Independent parallel clocks on each edge would let a front circumvent slow sites. A cutoff on the barrier gives a finite scaling window.

### Failure test

If $R^d$ independent signed pulses of size $R^{-d}$ accumulate coherently in time as a *stored sum* at a distant site, their rms is $R^{-d/2}$. For independent bounded centred marks of comparable variance the $b$th positive moment scales as $R^{-db/2}$ by the central limit theorem and uniform moment bounds. Testing a threshold once against the total gives expected distant event count of order $R^{d(1-b/2)}$, slower suppression. A systematic sign bias can remove suppression entirely. Thus one can separately test the small-pulse excess irreversible probability, the persistence of signed stress and the tail of waiting times between advances of one domain. The observed length exponent alone cannot separate these effects or establish the common-clock assumption.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003925/)

- [Atomistic coarsening near the glass transition](https://arxiv.org/abs/2207.00491)
- [Elastic facilitation model](https://arxiv.org/abs/2209.08861)
- [Additional progress on relaxation](https://arxiv.org/abs/2310.16935)
- [Berger, lower bound for sparse long-range percolation](https://arxiv.org/abs/math/0409021)
