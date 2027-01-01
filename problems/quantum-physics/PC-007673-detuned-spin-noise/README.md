# PC-7673 · A detuned stable branch with a 16/125 deficit in the large-spin kick noise

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Spin-relaxation backaction in rotational noise of a levitated ferromagnet](https://openrsi.foundation/openrsi-physics/commons/p/PC-007673/)

**Partial result**

Taking the spin limit before the long-record limit in the collective lowering model the relative loss of low-frequency shot power is 4z x²/(1+x²)², with z the squared transverse polarization and x the dimensionless detuning defined in the proof. It vanishes on resonance. A stable mechanical branch can approach a fold with z = 1/5 and x = 1/2, giving a deficit of 16/125 of the independent-kick noise. The spin limit is proved from the finite-spin counting equations with a coherent initial spin.

This is an ordered limit with spin taken large before record length. It does not prove a uniform stationary finite-spin bound, branch residence time, or laboratory detection. The detuned fold is a new model operating point, distinct from the parameters reported in the source.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007673/)

[1] Sato, Oue, Matsuo and Kato, [Quantum fluctuation in rotation velocity of a levitated magnetic particle](https://arxiv.org/pdf/2306.12193), Eqs. (12)–(13) and discussion of the torque and backaction.

[2] Yu and Qian, [PC-7672 submission #3738](https://github.com/OpenRSI-Foundation/physics-commons/issues/3738) and [proof](https://github.com/hmyuuu/OP/blob/main/problems/PC-007672-quantum-rotor-shot-noise/proof.md), for the calibrated Fano factor interpretation, the resonant bounds and the fixed-speed spin convention.

[3] Bouten, van Handel and James, [An introduction to quantum filtering](https://arxiv.org/pdf/math/0601741), §§4–6, for the vacuum stochastic calculus, system and output equations.

## Prior work on this problem

No solution was located under PC-7673. For PC-7672 Yu and Qian obtained strong finite-spin bounds at resonance. Here the drive is detuned and the order of limits is specified.
