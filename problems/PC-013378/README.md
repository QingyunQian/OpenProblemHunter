# PC-13378 · Fixed Sweep has Wilson covariance one at weak fields and zero at high temperature or strong fields in the thermodynamic limit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13378) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For the full periodic Gibbs state with both fields, I prove that the specified connected Wilson covariance after floor(√L) parallel Sweep rounds tends to one for β ≥ b₀ and hₓ,h_z ≤ h₀. It tends to zero for β ≤ b₁ at arbitrary fields, or for √(hₓ²+h_z²) ≥ h₁ at any fixed positive temperature. All four constants are positive and explicit.

I address both limits for the decoder in the question. A finite imaginary-time slab controls the measured defects. A flat shift varying through imaginary time cancels the individual decoded means on almost all activation patterns even with a longitudinal field. For strong fields, I cut the combined one-edge transfer matrix in two replicas and bound connecting paths between the actual readout tubes.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Full solution for the existence of the stated limiting regimes with sufficient parameter conditions. The constants are very conservative. The proof does not identify the phase boundary or classify every point plotted in the simulations.

## Sources

[Stated Gibbs-state problem and simulations](https://arxiv.org/abs/2607.00134), [Kubica and Preskill, Sweep Rule](https://arxiv.org/abs/1809.10145), [classical local-channel result](https://arxiv.org/abs/2610.27939), [general high-temperature locality](https://arxiv.org/abs/1309.0816).
