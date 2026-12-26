# PC-6629 · Discrete gyroscopic interference of a noisy asymmetric rotor with a pole expansion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Semiclassical theory and stochastic unravelling of quantum nanorotors across billions of angular-momentum states](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6629)

**Partial result**. Partial benchmark for a stretched asymmetric rotor and a commuting field-noise channel. General initial alignment, stronger asymmetry and long-time error control remain open.

For constants 1.02, 0.98, 1.60 ($`b=0.01`$ against 0.6), exact $`m=k=j`$ in each component, commuting dephasing at 0.04 and lower spins 6, 12, 24 and 48, the uncorrected complex fringe error is below 0.0015 on the 101 sampled times through 5. The stronger-asymmetry and initial-mixture tests exceed it. At large spin the spacing alone gives phase error about $`0.000333t`$ before wrapping in the absence of damping. The long-time accuracy here is numerical. The spacing correction is the zero-point term of the Bohr–Mottelson harmonic wobbling formula for a triaxial rotor. See [arXiv:1411.7130, Eqs. (12)–(14)](https://arxiv.org/pdf/1411.7130) and [arXiv:nucl-th/0412074, Eqs. (3)–(6)](https://arxiv.org/pdf/nucl-th/0412074). Here the spin points along the axis with largest rotational constant, so the oscillator lowers the energy from the upper pole. I apply this known formula to a stretched-state orientation fringe under commuting dephasing and compare the errors with full parity-sector evolution, including a preparation control.

This is the aligned high-spin regime of a marked rotor, without body-axis identification under rotations. It does not treat a generic cold librator released from a trap. The noise is uniform field jitter acting on a magnetic moment proportional to angular momentum. A gas-collision approximation is not assumed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
