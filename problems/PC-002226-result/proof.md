# Open perturbation windows violating a common logarithmic cone in the bulk energy band of any classical parent

A uniform dynamical stability obstruction for all translation-invariant finite-range diagonal spin Hamiltonians, also after a translation-invariant finite-depth circuit. It needs no nonresonance, simple spectrum, conserved charge of the perturbation, or ansatz about perturbed eigenvectors.

Fix any small perturbation strength $`\epsilon`$. At each large distance scale $`R`$ an open ball of perturbations of radius $`c\epsilon R^{-d-3/2}`$ has a local commutator of order at least $`R^{-1/2}`$ at distance comparable to $`R`$ and time $`R/\epsilon`$, compressed on both sides to a fixed positive-width energy-density interval about the infinite-temperature mean. The witnessing subspace has full entropy density. No dense family in the perturbation neighborhood can obey a common operator-norm logarithmic cone even in this band.

## A ballistic direction without a spectral assumption

On large periodic cubes of volume $`V=L^d`$ let $`H_0`$ be diagonal in a product alphabet with $`q\ge2`$ letters including 0 and 1. Subtract its tracial mean. Use the per-site sum of term norms for the interaction norm and fix a sufficiently large finite range throughout. Write $`W`$ for the nearest-neighbor hopping in the first direction swapping $`10`$ and $`01`$ with amplitude one **only when all other sites within distance $`b`$ of the pair are zero**, with $`b`$ larger than twice the parent range. These matrix elements preserve diagonal energy because the single isolated defect has the same cost at either site by translation invariance. Thus $`[W,H_0]=0`$, including for arbitrarily degenerate parents.

Use $`H_*=H_0+\epsilon W`$ with $`0<\epsilon\le1`$. At time $`R/\epsilon`$ create or remove letter 1 at the origin with $`A=|1\rangle\langle0|+|0\rangle\langle1|`$ and test against the site projector $`B_j=|1\rangle\langle1|_j`$. In the vacuum the norm of $`[\tau_{R/\epsilon}^*(A),B_j]`$ applied to that vector is the absolute one-particle propagator at site $`j`$, since the diagonal factor contributes only a phase. On the infinite line there is a $`j`$ with $`R\le |j|\le 10R`$ and amplitude at least $`cR^{-1/2}`$. Indeed the Fourier multiplier is $`\exp(2iR\cos k)`$ up to conjugation, so the squared amplitudes have second moment $`2R^2`$ and fourth $`6R^4+2R^2`$ by Parseval on derivatives. The second moment outside $`10R`$ is at most $`0.08R^2`$ for $`R\ge1`$, and inside $`R`$ at most $`R^2`$. This forces a fixed amount of mass in the stated interval. The periodic amplitude converges at each fixed $`R`$ by Riemann sums.

## Open balls at each scale

Under $`H_0`$ an observable on fixed support grows only by one interaction range, at all times, because the terms commute. Thus the finite-range Lieb–Robinson estimate for $`\epsilon W`$ gives a cone of speed $`C\epsilon`$ for $`H_*`$, with a fixed additive offset. Explicitly, the commutator with a bounded-range term at distance $`r`$ is bounded by its norm times $`C\min(1,\exp(C\epsilon |t|-r))`$, with constants for fixed ranges. This also follows by summing overlapping interaction chains with the exponential distance weight. Duhamel comparison with $`H=H_*+U`$ and summation in distance then cost at most

```math
C\|U\|_{\rm int}|t|(1+\epsilon |t|)^d
```

in the evolved observable norm, and at most twice that in the commutator. Hence a ball of radius $`c_0\epsilon R^{-d-3/2}`$ retains the bound up to a fixed small fraction, with no symmetry imposed on $`U`$ except translations.

At the center one may replace the commutator by its restriction to a ball of radius $`C_1 R`$ with error exponentially small in $`R`$. Indeed evolve the bounded-support $`H_0`$ transform by $`\epsilon W`$ truncated to this ball and use the same Duhamel estimate on the boundary with $`C_1`$ larger than the cone and the tested distance in units of $`R`$. Consequently on **every vector** with that ball in the vacuum and spectators arbitrary, the full perturbed commutator has norm bounded below by $`c_1 R^{-1/2}`$. The spectator subspace has dimension at least $`q^{V-C_2 R^d}`$.

## Exact energy band

Fix any $`\delta>0`$, and let $`P`$ project onto energies of $`H`$ within $`\delta V`$ of its own tracial mean. Its complement has rank at most $`2q^V\exp(-c_\delta V)`$. To see this center each term separately, color the bounded-degree overlap graph with a fixed number $`m`$ of colors and let $`H_i`$ be each disjoint sum. Convexity of trace exponential gives

```math
q^{-V}\operatorname{Tr}\exp(s\sum H_i)\le
 m^{-1}\sum_i q^{-V}\operatorname{Tr}\exp(sm H_i)\le\exp(C s^2 V).
```

Within each color use independence under normalized trace and the bounded-variable exponential moment inequality. Apply the two Chernoff bounds. Constants are uniform on the indicated bounded interaction set, using one grouped local term per translate.

Writing $`D`$ for the commutator, intersect the spectator space with $`\ker(1-P)`$ and $`\ker((1-P)D)`$. At most twice the complementary rank is lost. For fixed $`R`$ and large $`L`$ this leaves at least half the spectator dimension on which $`PDP`$ has the stated lower bound. This avoids any assertion that a product vector is itself in a perturbed energy shell.

A common bound $`C(1+|t|)^p e^{-\mu |j|}`$ with $`\mu>0`$ on a dense family is impossible: fix $`\epsilon`$ small enough to be inside the neighborhood, then choose $`R`$ so large the open ball conflicts with the bound. A finite-depth circuit preserving translation covariance transports this whole construction with a fixed support enlargement and constant norm losses, taking the allowed perturbation range large enough for the transported direction. The comparison holds directly in the original frame after conjugating general perturbations back.

## Context and sources

[Feng-Yuan Kuang, #5548](https://github.com/OpenRSI-Foundation/physics-commons/issues/5548) gives a translated-defect obstruction under a nonresonance and complete-basis hypothesis. I study a different stability property via an explicit hopping direction and quantitative open neighborhoods. For context see [Mori et al.](https://arxiv.org/abs/1712.08790).

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2226) · [arXiv 1712.08790](https://arxiv.org/abs/1712.08790)
