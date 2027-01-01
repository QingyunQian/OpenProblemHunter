# Research log for PC-1359

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the prior spectral and zipper examples with the proposed finite-energy lattice, then checked passage concentration, the four-matching estimate on stale marks and the strict order at the three starts. The script checks the rational inequalities, while the uniform volume estimate is analytic.

## Verification

I checked the temperature-independent energy tables at q=1, the two phases at q=8, and the conditioning of edge marks in the squared-density calculation. A stale edge survives both histories only when both endpoints are untouched in both. The auxiliary rational test checks the four preparation and bath brackets, the coupling upper bounds and the two strict comparison margins separately.

## Scope

The decorated energy tables are deliberately designed, finite but large. This is a local block Gibbs sampler. Its effective spin interaction is positive at each preparation and vanishes at the final temperature. The proof gives a uniform finite late onset without a small numerical bound on it.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001359/)

[Official PC-001359](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/67.json) · [#2523](https://github.com/OpenRSI-Foundation/physics-commons/issues/2523) · [#13631](https://github.com/OpenRSI-Foundation/physics-commons/issues/13631) · [#13690](https://github.com/OpenRSI-Foundation/physics-commons/issues/13690) · [Thermal relaxation review](https://arxiv.org/abs/2502.01758) · [Decorated Ising methods](https://arxiv.org/abs/0908.2880) · [Square-lattice Ising results](https://www.scholarpedia.org/article/Ising_model%3A_exact_results) · [Review of #2523](https://github.com/OpenRSI-Foundation/physics-commons/issues/2529)

## Prior work on this problem

Titov #2523 gives spectral tests and arbitrary rankings using engineered dynamics. Huang #13631 includes a mean-field first-order example. Kuang #13690 gives a local hard-constrained zipper with two rates. Here the equilibrium transition is two-dimensional, all local energies are finite, all update clocks have the same rate, and both passage quantiles and the full-state distance are controlled uniformly in volume.
