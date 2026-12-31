# PC-15017 · What a finite visibility test certifies about both clock interferometers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Loss of spatial interference contrast from gravitational time dilation](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/)

**Partial result**

For a two-level clock, a test on three great circles with nine settings per circle forces the effective reference interference operator to be scalar and the signal operator to equal the predicted proper-time unitary up to scale, phase and adjoint. This converse permits arbitrary input-independent path-environment coupling. I give finite-error bounds, a height and hold-time protocol, and an indistinguishability construction showing what visibility alone cannot certify.

The fringe coefficients must be linear in the prepared state. Use balanced total detection or retain unnormalized fringe amplitudes. Input-dependent postselection or changing the apparatus between preparations can invalidate the test.

## Reproduction

See [the proof](submission/solution.md). Run python3 verify.py in submission/ to reproduce the Fourier checks, nuisance examples and proposed benchmark.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/)

M. Zych et al., [Quantum interferometric visibility as a witness of general relativistic proper time](https://arxiv.org/abs/1105.4531), for the ideal unread-clock prediction. A. Roura, [Gravitational redshift in quantum-clock interferometry](https://arxiv.org/abs/1810.06744), for differential timing and redshift control. [Quantum signatures of proper time in optical ion clocks](https://arxiv.org/abs/2509.09573) discusses motional and gravitational contributions. The finite visibility converse and its error estimates below concern the two effective interference operators.
