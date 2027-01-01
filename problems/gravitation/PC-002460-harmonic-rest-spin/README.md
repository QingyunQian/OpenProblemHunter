# PC-2460 · A harmonic rest-frame horizon charge and a leading spin-orbit matching test for precessing binaries

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Matching precessing black-hole spin directions between post-Newtonian theory and numerical relativity](https://openrsi.foundation/openrsi-physics/commons/p/PC-002460/)

**Full solution**

I give a gauge-fixed map from an apparent-horizon rotation integral to the covariant-SSC spin in harmonic PN coordinates. In the matched inspiral expansion it includes the order-v² boost and potential terms and reproduces the leading spin-orbit precession for arbitrary tilts. An analytic binary test checks the phase-dependent directions and both lengths, including the doubled orbital harmonic that appears if the boost is omitted.

This is an analytic test at the continuum level on the matched inner and outer expansion, without a numerical simulation. I work on bounded numbers of orbits at fixed mass ratio, away from extremality and free transients. A spin direction requires nonzero spin. No accuracy claim is made in other NR gauges without reconstructing the specified frame, over a radiation-reaction time, or for higher spin couplings. The test answers the accuracy question by independent analytic expansions. The suggested public-simulation comparison would additionally test implementation and gauge reconstruction.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002460/)

- [Official expert statement, shard 123, PC-002460](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/123.json). The suggested simulation is an entry point. The requested test here compares analytic coefficients.
- [Black Hole Spin Axis in Numerical Relativity](https://arxiv.org/abs/1708.07325), [Finding black hole spins efficiently during a numerical binary evolution](https://arxiv.org/abs/2608.12211) and the [PN/NR precession comparison](https://arxiv.org/abs/1502.01747) for axis and gauge issues.
- [Cook and Scheel](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.56.4775), [Ireland et al., Appendix B](https://arxiv.org/pdf/1512.05650#page=17) and [precessing asymptotic matching](https://arxiv.org/abs/1608.01033) for the harmonic inner chart and matched framework.
- [Kidder](https://arxiv.org/abs/gr-qc/9506022) for the independent leading spin-orbit equation and [Faye, Blanchet and Buonanno](https://arxiv.org/abs/gr-qc/0605139) for the covariant spin formalism.
