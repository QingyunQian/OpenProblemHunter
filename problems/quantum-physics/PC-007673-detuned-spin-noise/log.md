# Research log for PC-7673

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The resonant calculation of Yu and Qian does not give the detuning curve. A centered spin representation preserves the shared vacuum driving of the spin and the output. The finite-time error estimate allows the spin limit first. The remaining linear system yields a detuned response that can be tested against the separate fold equations.

## Verification

The shift of the collapse operator cancels the transverse Hamiltonian in the drift but must be undone in the count. I checked the vacuum quadrature signs, the banded-operator moment argument at fixed record length, and both coefficients from inverting the transverse drift. The fold equation fixes v/ω = 5/8 at x = 1/2, and the curvature bracket is 1/10. Taking the long-time limit first is not justified by this argument.

## Scope

This is an ordered limit with spin taken large before record length. It does not prove a uniform stationary finite-spin bound, branch residence time, or laboratory detection. The detuned fold is a new model operating point, distinct from the parameters reported in the source.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007673/)

[1] Sato, Oue, Matsuo and Kato, [Quantum fluctuation in rotation velocity of a levitated magnetic particle](https://arxiv.org/pdf/2306.12193), Eqs. (12)–(13) and discussion of the torque and backaction.

[2] Yu and Qian, [PC-7672 submission #3738](https://github.com/OpenRSI-Foundation/physics-commons/issues/3738) and [proof](https://github.com/hmyuuu/OP/blob/main/problems/PC-007672-quantum-rotor-shot-noise/proof.md), for the calibrated Fano factor interpretation, the resonant bounds and the fixed-speed spin convention.

[3] Bouten, van Handel and James, [An introduction to quantum filtering](https://arxiv.org/pdf/math/0601741), §§4–6, for the vacuum stochastic calculus, system and output equations.

## Prior work on this problem

No solution was located under PC-7673. For PC-7672 Yu and Qian obtained strong finite-spin bounds at resonance. Here the drive is detuned and the order of limits is specified.
