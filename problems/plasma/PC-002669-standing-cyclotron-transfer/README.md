# PC-2669 · Cross-wave work in linear response and sensitivity of orbit profiles to magnetic phase

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002669/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13878#issuecomment-8207283620) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/f673c9516f237959073c08031c4e7320118b8d71/problems/plasma/PC-002669-standing-cyclotron-transfer)

**Partial result.** The exact odd part of the linear work is an interference quadrature. Full orbits at amplitude 0.02 differ substantially. At z = −1.4 and resonance the real-frequency magnetic prescription gives (+0.174, −0.175), compared with (−2.55, +5.09) using the complex eigenfrequency in the denominator.

I withdraw the assignment of the reference finite-amplitude asymmetry to linear response and the claimed robust central reversal. The analytic statement is about the linearized distribution. The nonlinear comparisons are numerical tests of specified drives.

The review identified the frequency mismatch. I separate eigenmode ratios from a real-frequency drive, compare ten speeds at four positions and integrate both sides with two quadratures and a weak-drive control.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy, SciPy and g++ supporting C++17. Run python3 -B orbit.py and compare [orbit.txt](orbit.txt). The prior verify.py reproduces the historical linear table and uses the superseded magnetic convention for its nonlinear tests. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-002669/)

[Original paper, Sec. V and Appendix B](https://arxiv.org/pdf/2507.19436)

Text and data CC BY 4.0. Code Apache-2.0.
