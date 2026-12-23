# A quantitative roughness obstruction for disorder-selected ground-state walls

Gaussian bonds, all dimensions in the question. The exclusions hold simultaneously for all ground states, with no restriction on how the boundaries read the disorder.

No pair can have opposite relative spins on the two faces of even a single large axis-aligned plate of side comparable with $`R`$ and thickness below $`c_d\log R/\log\log R`$ inside the radius-$`R`$ box, eventually almost surely. More generally a disagreement set of size $`s`$ stays a positive Hamming fraction away from every deterministic family of fewer than $`\exp(c_d s)`$ candidate shapes, at scales $`s\gg\log R`$. A conditional version quantifies how much local disorder information is necessary.

## Uniform forcing

Write $`u_x=\sigma_x\tau_x`$ for two ground configurations. For a prescribed straight path of $`h`$ bonds, require all its bond magnitudes to exceed one and every other bond incident on its vertices to have magnitude below $`1/(8d(h+1))`$. Then every ground state satisfies all the path bonds. In fact if one were unsatisfied, flipping the prefix up to that bond changes its satisfaction at energy gain greater than two, with all side and end costs bounded by $`2\cdot2d(h+1)/(8d(h+1))`$. This uses only a finite flip. Hence the two endpoint values of $`u`$ must agree, irrespective of all boundary choices or of the signs on the forced path.

For independent standard Gaussian couplings the event has probability at least $`\exp(-C_d h\log(2h))`$ by a small interval bound and independence. Only a fixed positive upper-tail probability at some scale and a polynomial lower small-ball bound at zero are needed after rescaling.

## Plates

For any fixed axis-aligned plate of integer thickness $`h`$ with transverse side at least $`R/4`$ inside $`[-R,R]^d`$, select columns spaced three apart in each transverse direction. At least $`c R^{d-1}`$ columns have disjoint incident bond sets. The number forced dominates a binomial with that many trials and parameter $`\exp(-C_d h\log(2h))`$ (round counts down). For $`1\le h\le c_d\log R/\log\log R`$ with $`c_d`$ small, the mean is at least $`R^{(d-1)/2}`$ eventually. The probability of fewer than half this many is exponentially small in that power by the binomial tail bound. Summing over the polynomial number of plates and integer $`R`$ proves the assertion by Borel–Cantelli. In particular even exceptional columns numbering less than half that power cannot rescue the opposite-face prescription. A wall sandwiched between two such planes with fixed opposite half-space values is excluded even if its position and thickness are chosen retrospectively.

## Arbitrary shapes and partial observation

Let $`B_R`$ be the internal bonds. For a proposed subset $`F\subset B_R`$ of size $`s`$, greedily select at least $`s/K_d`$ edges whose incident neighborhoods are disjoint. One can use $`K_d=100d^3`$ by counting edges incident within distance one of either endpoint. The one-bond force events are independent with probability $`p_d>0`$. The true disagreement set $`D=\{xy:u_x\ne u_y\}`$ must omit every forced edge. Thus

```math
\mathbb P(\exists\,\sigma,\tau:\ |F\setminus D|\le p_d s/(2K_d))
 \le \exp(-p_d s/(8K_d)).
```

This inclusion in a measurable binomial event also gives the outer probability version. Put $`a=p_d/(16K_d)`$. Union bounds over at most $`\exp(a s)`$ prescribed sets of each size and summation over $`s\ge (4/a)\log R`$ and $`R`$ prove the simultaneous assertion, using the internal restriction of $`D`$. For example axis-aligned lattice descriptions by unions of $`o(s/\log R)`$ rectangles have this low entropy: each rectangle takes $`O_d(\log R)`$ bits. This applies to edge sets described by rectangles of each orientation.

The same probability bound holds conditionally if the proposed sets and their selected disjoint neighborhoods are measurable from observations outside a **fixed** withheld set and all selected incident bonds lie in that set. There is also an information formulation for arbitrary observations. Let $`F`$ have fixed size $`s`$, chosen using any randomization and any disorder information, and let $`p`$ denote the joint probability it approximates some wall within the displayed tolerance. Compare with the product of its marginal law and the disorder law. Under the product law the binomial bad event has probability at most $`e^{-2as}`$. Under the actual law it has probability at least $`p`$. Binary data processing for that event gives

```math
I(F;J)\ge 2as p-\log 2
```

in nats. In particular a typical selected large wall must itself encode linearly much disorder information. This does not imply a communication lower bound on boundary data, since interior optimization also sees the couplings.

## Context and sources

[Newman and Stein](https://arxiv.org/abs/cond-mat/0103616) address interfaces under metastate hypotheses. Here a local forcing argument works for all infinite ground states at once, including states obtained by measurable disorder-dependent choices.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5206) · [arXiv cond-mat/0103616](https://arxiv.org/abs/cond-mat/0103616)
