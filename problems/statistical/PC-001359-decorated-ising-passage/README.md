# PC-1359 · Equal-rate heat baths on a decorated square lattice separate phase crossing from late relaxation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Exact relation between phase-transition crossing times and asymptotic final-relaxation Mpemba effects](https://openrsi.foundation/openrsi-physics/commons/p/PC-001359/)

**Full solution**

In one finite-energy two-dimensional ferromagnetic Ising decoration with a first-order thermal transition, three Gibbs starts have strict passage order 6, 2, 4 in the temperature parameter used below and strict late distance order 6, 4, 2. The mean and every fixed interior passage quantile give the stated ordering at large sizes. The full chi-square order holds for all sufficiently late times with a size-independent onset. A general criterion for the same heat-bath class compares average and squared standardized spin displacements.

The decorated energy tables are deliberately designed, finite but large. This is a local block Gibbs sampler. Its effective spin interaction is positive at each preparation and vanishes at the final temperature. The proof gives a uniform finite late onset without a small numerical bound on it.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](check_decorations.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001359/)

[Official PC-001359](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/67.json) · [#2523](https://github.com/OpenRSI-Foundation/physics-commons/issues/2523) · [#13631](https://github.com/OpenRSI-Foundation/physics-commons/issues/13631) · [#13690](https://github.com/OpenRSI-Foundation/physics-commons/issues/13690) · [Thermal relaxation review](https://arxiv.org/abs/2502.01758) · [Decorated Ising methods](https://arxiv.org/abs/0908.2880) · [Square-lattice Ising results](https://www.scholarpedia.org/article/Ising_model%3A_exact_results) · [Review of #2523](https://github.com/OpenRSI-Foundation/physics-commons/issues/2529)

## Prior work on this problem

Titov #2523 gives spectral tests and arbitrary rankings using engineered dynamics. Huang #13631 includes a mean-field first-order example. Kuang #13690 gives a local hard-constrained zipper with two rates. Here the equilibrium transition is two-dimensional, all local energies are finite, all update clocks have the same rate, and both passage quantiles and the full-state distance are controlled uniformly in volume.
