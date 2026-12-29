# PC-90195 research and verification milestones

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This is a summary of the mathematical work and reproducible checks performed with OpenAI Codex on 29 December 2026. The result addresses the balanced lower bound and pure logical distances. The unrestricted $N^{2/3}$ problem remains open.

## Problem and prior work

The [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2001) asks for a constant-rate family with bounded input weights and an unrestricted distance lower bound of order $N^{2/3}$. We used the XYZ product convention in [Leverrier, Apers and Vuillot](https://arxiv.org/abs/2011.09746) and checked the [earlier solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/2423) against its [pinned proof](https://github.com/DelicateNorman/pc-90195/blob/0ab93f3e339882b1e52479d2c93bbeeae5ffd73b/submission/proof.md). Zhang and Cui proved the balanced exponent $4/9-\epsilon$ using three quotient tests, small-support polynomial inverses and local ball estimates.

## Results developed in this investigation

1. A direct recovery argument shows that fixing one input can already give $\Theta(\sqrt N)$ under the stated quantifiers. The balanced comparison keeps all six input dimensions of order $N^{1/3}$.
2. With semisimple zero on the third axis and nonzero spectral separation from the first, two quotient tests suffice. A matched-support determinant argument over $\mathbb F_4$ supplies nonsingular check Gram matrices. A sparse symmetric binary multiplier of logarithmic order yields the first balanced family of rate $1/41$ and exponent $1/2-\epsilon$. A membrane upper bound for this family identifies the distance loss from the growing auxiliary spaces.
3. The second construction combines the [Ramanujan 2-lifts of Marcus, Spielman and Srivastava](https://arxiv.org/pdf/1304.4132#page=9) with local constraint matrices and fixed edge weights. Over the binary field each 2-lift preserves the set of eigenvalues. An estimate for the remaining graph edges and active vertices gives polynomial recovery. Separating the spectra at the base level now costs a fixed auxiliary dimension. The exact pure-Pauli distances are products of two classical distances and grow as $N^{2/3}$.
4. A coefficient comparison for polynomial inverses shows that the pair of independent ball estimates has an exponent ceiling strictly below $1/2$ at each fixed degree bound. This statement concerns the lower-bound technique. An upper bound on the unrestricted distance of the second family below $N^{2/3}$ has not been established.

## Checks and scope

The [verification notes](README.md) link all scripts and outputs. The [first verifier](verify.py) and the pinned proposal calibration ran on one remote CPU host. The [lift verifier](lift_verify.py) ran on another. All used low-priority CPU processes. The tests include failures after relaxing the spectral hypotheses, original commutator perturbations, an exact polynomial recovery test on small supports and exhaustive pure centralizers on a separate small instance. These checks exercise the algebraic claims. The infinite families are justified by the proofs.
