# Exterior-uniform exchange bounds and a conditional entropy floor at the ARW threshold

Structural restrictions on every subsequential local law from all-active initial data, and from mixed initial data when the critical input does not fixate. They apply already before taking the limit in the all-active case.

Conditional on everything outside two neighboring sites, the odds of the two one-sleeper patterns lie between $`1/[2d(1+\lambda)]`$ and $`2d(1+\lambda)`$ whenever their total conditional probability is positive. This implies full conditional support within every allowed finite particle-count class on connected sets, quantitative entropy bounds and an explicit error term for unvisited initial sleepers.

## Local comparison

Write $`p=\lambda/(1+\lambda)`$ and $`b=1/(2d(1+\lambda))`$. Stabilize first in a finite set with killing at exits, using independent instruction stacks (sleep with probability $`p`$, each particular jump with probability $`b`$). Fix neighbors $`x,y`$ in the set. For any event $`E`$ of the final occupations off these two sites we claim

```math
P(01,E)\ge b P(10,E,\ x\text{ slept by instruction}).
```

The two entries are in order $`x,y`$. An initial sleeper never awakened does not count as having slept by instruction.

Use weak stabilization holding one active particle at $`x`$: topple other active sites and topple $`x`$ whenever it has at least two, until none of these operations is possible. These are legal topplings. If already stable, stop. Otherwise exactly one active particle remains at $`x`$. This is a trial. Read its next instruction. A sleep terminates, and after a jump repeat weak stabilization. These finite-volume operations terminate almost surely: a legal procedure can empty the box by finitely many prescribed jumps along paths to the exterior from a bounded total number of particles, or leave only stable sleepers, and the Abelian property applies. For example on a full legal run choosing jumps down the distance to the sink reduces total distance at each step and has uniformly positive probability in a finite box at fixed total count.

At any trial with $`y`$ empty and the remaining sites realizing $`E`$, a sleep gives $`10,E`$ with probability $`p`$. A jump to $`y`$ followed by sleep there gives $`01,E`$ with probability $`bp`$, since the unused instruction at $`y`$ is fresh. These are both terminal alternatives. The first alternatives as the trials vary account for **every** final $`10,E`$ in which $`x`$ slept by instruction: toppling $`x`$ with two or more can never leave a sleeper. The second alternatives are disjoint over trials, since no trial at $`x`$ follows them. Conditioning on the revealed history before each trial and summing proves the inequality. Exchange $`x,y`$ for its reverse.

In the fixating infinite system, finite-volume odometers increase under exhaustion and become constant on any fixed finite neighborhood. Thus final local states and whether a final sleeper was never activated stabilize. For cylinder exterior events we get

```math
\mu_t(01,E)\ge b\mu_t(10,E)-b\,P(x\text{ initially sleeping and never activated}).
```

For all-active input the error is zero. For mixed input use the common stack and increasing Poisson coupling through the endpoint. If the endpoint does not fixate almost surely, each site topples there: unbounded activity propagates along every neighboring edge by the stacks. Each first toppling has a finite legal witness using finitely many Poisson arrivals, almost surely all strictly before the endpoint. Monotonicity of the odometer thus sends the error to zero. This argument requires only that the probability of no toppling at the selected site vanish. It does not presume that the stable occupations increase.

Pass to any local subsequential limit, then extend the zero-error measure inequalities to the full exterior sigma field by the monotone class theorem. In particular, conditional on the exterior and pair count one, either pattern has probability in $`[b/(1+b),1/(1+b)]`$.

## Consequences for candidate limits

For a finite connected set $`F`$, condition on its exterior. Apply the measure inequalities also specifying the other sites of $`F`$. They compare the conditional masses of any two binary words differing by an adjacent particle-hole exchange. The fixed-count exchange graph is connected: neighboring transpositions generate all permutations, and swaps of identical letters can be omitted. More explicitly a spanning tree can fix its leaves successively, moving the nearest required symbol along a path to the leaf before removing it. At most $`|F|^2`$ exchanges suffice. Given the exterior and any count $`k`$ of positive conditional mass, each word therefore has conditional probability at least $`b^{|F|^2}/\binom{|F|}k`$.

There is a much better entropy estimate. For any matching of nearest-neighbor edges inside $`F`$, condition on the exterior, all pair counts and unmatched bits. By the entropy chain rule and conditioning each pair additionally on all the other pairs,

```math
H(\eta_F\mid\eta_{F^c})\ge h(b/(1+b))\sum_{xy\ \mathrm{matched}}P(\eta_x\ne\eta_y),
```

with $`h`$ binary entropy. Thus any translation-invariant such limit has entropy density at least half the binary-entropy factor times the largest directional nearest-neighbor disagreement probability, by using parallel matchings exhausting growing boxes. The bound is strictly positive unless the law is supported on spatially constant configurations. These are conditional restrictions independent of any a priori correlation length.

## Context and sources

I use the Abelian stack construction of the [ARW survey](https://doi.org/10.1214/19-PS339) and the local-limit question of [Levine and Silvestri](https://arxiv.org/abs/2306.01698). The extra ingredient is pairing two different terminating instructions at every weak stabilization trial, keeping the entire exterior fixed.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7378) · [arXiv 2306.01698](https://arxiv.org/abs/2306.01698) · [Source 2](https://doi.org/10.1214/19-PS339)
