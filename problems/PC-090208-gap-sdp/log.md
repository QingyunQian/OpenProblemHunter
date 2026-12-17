# Work log · 17 December 2026 UTC

- Read the exact anticommutator convention in [#2181](https://github.com/OpenRSI-Foundation/physics-commons/issues/2181) and checked the hierarchy and catalogue sources. Considered the dual problem on locally translation-invariant marginals.
- Comparing the second moment of an open sum with the dual objective leaves a boundary issue. An open-chain gap can measure edge states. Joining the interval to a large ring via two virtual boundary maps replaces the open gap by the periodic gap.
- The finite ground subspace can be degenerate. Local compactness on a fixed interval controls its overlap with a support defect as the rest of the ring grows. This limit precedes division by the local energy.
- A bounded absolute seam cost would still fail for rare excitations. Conditioning on a support defect would give a second infinite ground state if the fixed buffer defect probability were much larger than the energy density. This proves the relative cost estimate.
- Reused the fixed buffer estimate for growing blocks and chose logarithmic buffers using transfer contraction. This gives the convergence rate in [Section 5](proof.md#5-convergence-including-a-rate).
- Used a matrix-unit model with two different stationary weights to check orientations and normalization and included a wrong-index control.
