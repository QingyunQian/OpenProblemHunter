# PC-15864 · A drain-free vortex with a resolvable barrier ringdown in the full radial Bogoliubov response

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Light-ring resonances in a drain-free polariton vortex](https://openrsi.foundation/openrsi-physics/commons/p/PC-015864/)

**Full solution**

Yes in a coherently driven polariton model. For charge 4, m=48 and a 140 μm ring the local outgoing pole is 0.8902−0.1558i meV relative to the pump, while a regular disk with only uniform radiative loss gives 0.8902−0.1556i meV from free decay. Increasing the barrier width parameter from 4 to 7 μm lowers the measured decay energy from 0.1858 to 0.1209 meV.

A numerical feasibility result for complex pump shaping, an instantaneous repulsive interaction and negligible reservoir. The local scattering resonance describes a finite-time disk response. It is not an exact complex eigenvalue of the finite disk. No experimental observation or detector noise floor is claimed.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015864/)

[Coherently driven vortex model, spectroscopy and lifetime](https://arxiv.org/pdf/2507.14539).
