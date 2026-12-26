# PC-3681 · Method and verification

The vector calculation uses a quarter-turn involution and a classical sign that survives specialization. A fundamental loop around the incoming pair has a simple character eigenvalue. Its powers cross into a nested sequence of subspaces bounded by highest weight, fixing an orthogonal-polynomial transform in the dimension metric. The adjoint requires resolving vertex multiplicities and bending matrix units. The checks are exact algebraic substitutions and comparisons within the derivation.

## Checks to read alongside the proof

- The normalized vector transformation exchanges the vacuum vector and the normalized dimension vector. Its explicit rank-one expression squares to the identity. The inverse dimension conversion recovers the scattering normalization. Acting on the braid and evaluating the pseudoreal level-two example tests the sign.
- The single-row and single-column formula follows from the independent Wilson-loop pairing argument. At the doublet and fundamental it gives the two-channel formula. At exterior degree two for SU(4) level four, the node spacing from the loop agrees with the adjoint row from the orthogonal vector derivation. This fixes the third row by orthogonality up to phase.
- For the SU(3) adjoint at level three the multiplicity decomposition gives seven units, and the vacuum row has unit inverse-metric norm. Its vanishing on off-diagonal units checks that the two vertex labels cannot be collapsed to a single channel label.

These checks are analytic. The proofs do not depend on floating-point computations. The [official problem shard](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/aa78b8715ea84006ff0a089a178258d016974acd/data/commons/p/184.json) specifies expert verification.

## Supplementary numerical checks

The original [analytic submission](https://github.com/QingyunQian/OpenProblemHunter/tree/a317fda0cce290ba341b8f1622f8845744b06d6d/problems/PC-003681-solution) remains available. The program was run after connectivity returned. The proof and claim are unchanged.

- At levels 2 through 9 the program tests Eq. (2) on SO(N) for N from 5 through 9 and USp(2N) for N from 2 through 7. It checks the dimension metric, involution, braid action and the explicit USp(4) level-two block.
- For SU(N), N from 2 through 8 at those levels, the program constructs Eq. (4) by weighted QR for every allowed symmetric degree from 1 through k and exterior degree from 1 through N−1. It checks the metric, the polynomial degree flag and the fundamental coefficients. For the exterior square of SU(4) it also compares every entry with Eq. (2) for the SO(6) vector, after permuting both axes. The flag and metric tests verify the implementation. The comparison across the two constructions is a separate consistency test.
- The SU(3) adjoint calculation constructs the generators on six-box paths and on twelve-box paths ending at the vacuum. It checks unitarity, adjacent braid relations, projector identities, the Gram matrix of the bent units, fourth power of the crossing matrix, vacuum coefficients and the dimension metric. The resulting matrices have orders 2, 7 and 8 at levels 2, 3 and 4. The program also compares the full level-two answer with Eq. (3) and the level-three vacuum row with the explicit formula.

The maximum absolute entry error for each numerical comparison must be below 2 × 10⁻¹⁰. Gram–Schmidt drops candidate columns with residual norm at most 10⁻⁷. A separate dimension check guards the ranks. Last digits and the sign on printed zeros can depend on the numerical libraries. The tests establish consistency of finite examples. They do not test the physical crossing prescription itself.

Developed with Codex. See the [dated research record](trace/README.md).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
