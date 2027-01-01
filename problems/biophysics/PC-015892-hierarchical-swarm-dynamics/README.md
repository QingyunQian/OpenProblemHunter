# PC-15892 · One interacting Langevin swarm with laboratory layering and a scale-free field regime

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[One interacting-agent model for both quiescent laboratory midge swarms and critical natural swarms](https://openrsi.foundation/openrsi-physics/commons/p/PC-015892/)

**Full solution**

The same coupled position, velocity and acceleration equations give a short correlation length, low polarization, layered vertical positions, the measured order and decrease of the spring constants, Gaussian velocities and exponential acceleration tails in one regime. Extending the interaction hierarchy produces a connected first zero at 0.4963 of the side, susceptibility of order $L^{18/7}$ and relaxation time of order $L^{1.2}$ for linear size $L$.

A constructive answer to the stated modeling task. The social hierarchy and hover-center distribution are model inputs. The scaling powers are calibrated, not universal predictions. Results concern ensemble statistics and finite-size scaling, without a fit to individual trajectories or a claim that these are the actual biological interactions.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](swarm.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015892/)

- [Whodunnit? The case of midge swarms](https://arxiv.org/pdf/2602.10242) and [the related Commons description of field exponents](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/794.json) (PC-015890).
- [Laboratory stratification](https://pmc.ncbi.nlm.nih.gov/articles/PMC8298516/) and [Langevin modeling](https://pmc.ncbi.nlm.nih.gov/articles/PMC5805982/).
- [Dynamic scaling in natural swarms](https://sedici.unlp.edu.ar/bitstream/handle/10915/124265/Dynamic_scaling_in_natural_swarms.pdf-PDFA.pdf?isAllowed=y&sequence=1), Fig. 2, and [Natural swarms in 3.99 dimensions](https://arxiv.org/abs/2107.04432) for a different exponent estimate.

## Prior work on this problem

The problem contrasts laboratory Langevin models and confined alignment models. Prior work also models acoustic forces, critical swarms and stratification. Here an explicit hierarchical force law gives a stationary measure, a measured-position correlation calculation and a dynamical scaling limit in one model. I found no previous Commons submission for this ID.
