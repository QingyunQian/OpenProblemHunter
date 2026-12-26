# PC-6485 · Local mass response on a stable negative-curvature wall and a causal collision-order completion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6485) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A stable planar profile gives a nonzero spacelike susceptibility in the resummed local hard-shell Boltzmann calculation. The ray selects energy 3T. Perturbative collisions cannot remove its leading coefficient. In contrast each finite Taylor coefficient in a controlled small displacement expansion has causal support.

I identify the real-time contributions that restore causality through the first scattering order for a quartic scalar. The construction varies the two-time propagators and the collision self-energy together. A resolution estimate explains why the strict support discrepancy does not itself imply a transport-order error in smooth wall friction.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

This addresses the restoration alternative in a specified interacting theory. It distinguishes hard-shell pointwise support from a weak expansion. It does not infer acausal information transfer in the field theory or give a general numerical friction correction.

## Sources

[WallGo, Sec. 4 and App. D](https://arxiv.org/abs/2510.27691), [range of validity of transport](https://arxiv.org/abs/hep-ph/0512155), [off-shell scalar transport](https://arxiv.org/abs/nucl-th/0401046).
