# PC-1819 · 25 December 2026 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6661#issuecomment-8052195460) · [Revised proof](proof.md) · [New test](revision_check.py) · [Output](revision_output.txt)

The reviewer's separation of 3a in rest time and 2.5a in distance is timelike but has disjoint supports. The noncommutation statement has been corrected throughout. Collapse labels are latent, the geometry and marks are exogenous, and local Hamiltonians act separately at each site.

### A density of genuinely noncommuting pairs

The reviewer's example is stable under small perturbations. A time separation of $`3a`$ and a spatial separation of $`5a/2`$ give timelike centers and no common active spin because the two open spatial balls of radius $`a`$ are disjoint. Such pairs commute with probability one.

Conversely fix a lattice spacing $`h<a/\sqrt d`$. Consider ordered pairs with displacement $`(t,z)`$ satisfying $`3a<t<4a`$ and $`\|z\|<a/2`$. A nearest lattice point to the first center is within $`\sqrt d\,h/2<a/2`$, hence strictly inside both spatial balls. Both weights are positive there. The squared normalized Hilbert–Schmidt norm of the generator commutator on the union of sites is

```math
2^{-m}\operatorname{Tr}([Q_x,Q_y]^\dagger[Q_x,Q_y])=4\|\mathbf n_x\times\mathbf n_y\|^2\sum_{j=1}^m(w_{xj}w_{yj})^2.
```

This follows from orthogonality of different Pauli strings. Its conditional mean over the marks is $`8\sum_j(w_{xj}w_{yj})^2/3`$. The zero set has probability zero. With free rotations, each common site separately still has a cross product with continuous independent axes. The formula with a single cross product applies before those rotations.

For two inserted centers in that displacement range there is no mutual conflict. Each exclusion neighborhood has time extent less than $`a`$ on either side, so these neighborhoods are disjoint. The two-point Poisson insertion formula, or conditioning on one candidate in each of two infinitesimal disjoint cells, gives joint survival probability $`e^{-2\lambda W_d}`$. Integrating over the displayed displacement set gives the following intensity per unit spacetime volume of first centers, counting ordered pairs in this set:

```math
\lambda^2 e^{-2\lambda W_d}\,a V_d(a/2)^d>0.
```

Counts in translated unit boxes depend only on candidates in bounded enlargements. Partition the boxes into finitely many sublattices with disjoint enlargements and apply the independent strong law on each. This proves the same asymptotic pair density. The commutator statement concerns observables. Special input states can still be insensitive to the order.
