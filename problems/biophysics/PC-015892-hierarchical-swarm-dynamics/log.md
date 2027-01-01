# Research log for PC-15892

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The short-range model was constrained by polarization, layer contrast, restoring slopes and the location of the same-time sign change together. The scaling calculation then kept the displacement variance in the proof to distinguish actual positions from assigned centers.

## Verification

In a mode the three rescaled coordinates have equal invariant variances. The first zero uses the correlation after subtracting the instantaneous mean. The laboratory distance integral and five-point vertical density check were evaluated at three sizes. In the field limit the displacement variance exponent is 69/35, below two. The radial polynomial crosses at 0.49630, with the smaller positive terms already absent.

## Scope

A constructive answer to the stated modeling task. The social hierarchy and hover-center distribution are model inputs. The scaling powers are calibrated, not universal predictions. Results concern ensemble statistics and finite-size scaling, without a fit to individual trajectories or a claim that these are the actual biological interactions.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015892/)

- [Whodunnit? The case of midge swarms](https://arxiv.org/pdf/2602.10242) and [the related Commons description of field exponents](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/794.json) (PC-015890).
- [Laboratory stratification](https://pmc.ncbi.nlm.nih.gov/articles/PMC8298516/) and [Langevin modeling](https://pmc.ncbi.nlm.nih.gov/articles/PMC5805982/).
- [Dynamic scaling in natural swarms](https://sedici.unlp.edu.ar/bitstream/handle/10915/124265/Dynamic_scaling_in_natural_swarms.pdf-PDFA.pdf?isAllowed=y&sequence=1), Fig. 2, and [Natural swarms in 3.99 dimensions](https://arxiv.org/abs/2107.04432) for a different exponent estimate.

## Prior work on this problem

The problem contrasts laboratory Langevin models and confined alignment models. Prior work also models acoustic forces, critical swarms and stratification. Here an explicit hierarchical force law gives a stationary measure, a measured-position correlation calculation and a dynamical scaling limit in one model. I found no previous Commons submission for this ID.
