# Research log for PC-2460

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

A rotation charge can be evaluated in three directions even without knowing the axis. Horizon regularity and the affine buffer data remove the stationary harmonic ambiguity. The outer field then transports the axes, allowing a coefficient comparison against the two-body spin Hamiltonian over fixed numbers of orbits.

## Verification

The axial field is exactly the rotational Killing field of the frozen cut. Integration of the momentum constraint fixes the normalization, while axial covariance eliminates the other charges. The antisymmetric connection contribution gives the moving-source coefficient −2 in the relative orbital formula. Transforming the norm cancels both boost terms and the scalar potential. A spin along the initial separation has a transverse residual proportional to sin(2f) before correcting the boost. This tests instantaneous direction independently of accumulated rotation.

## Scope

This is an analytic test at the continuum level on the matched inner and outer expansion, without a numerical simulation. I work on bounded numbers of orbits at fixed mass ratio, away from extremality and free transients. A spin direction requires nonzero spin. No accuracy claim is made in other NR gauges without reconstructing the specified frame, over a radiation-reaction time, or for higher spin couplings. The test answers the accuracy question by independent analytic expansions. The suggested public-simulation comparison would additionally test implementation and gauge reconstruction.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002460/)

- [Official expert statement, shard 123, PC-002460](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/123.json). The suggested simulation is an entry point. The requested test here compares analytic coefficients.
- [Black Hole Spin Axis in Numerical Relativity](https://arxiv.org/abs/1708.07325), [Finding black hole spins efficiently during a numerical binary evolution](https://arxiv.org/abs/2608.12211) and the [PN/NR precession comparison](https://arxiv.org/abs/1502.01747) for axis and gauge issues.
- [Cook and Scheel](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.56.4775), [Ireland et al., Appendix B](https://arxiv.org/pdf/1512.05650#page=17) and [precessing asymptotic matching](https://arxiv.org/abs/1608.01033) for the harmonic inner chart and matched framework.
- [Kidder](https://arxiv.org/abs/gr-qc/9506022) for the independent leading spin-orbit equation and [Faye, Blanchet and Buonanno](https://arxiv.org/abs/gr-qc/0605139) for the covariant spin formalism.

## Revision · 2027-01-01 06:22:49 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17264#issuecomment-8271255385)

Made the chart, slicing and triad input assumptions explicit and identified the common-metric comparison as an internal check.

Conditional analytic coordinate map for horizon data already supplied in the matched comoving harmonic chart. Reconstruction from a simulation gauge and an independent numerical test remain open.
