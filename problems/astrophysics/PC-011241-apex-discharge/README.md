# PC-11241 · A pair-starvation crossing at 0.75 rad in a twisted magnetar discharge model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can magnetic pair supply limit a quasi-steady magnetar twist?](https://openrsi.foundation/openrsi-physics/commons/p/PC-011241/)

**Partial result**

In a self-similar force-free sequence with 5×10¹⁴ G polar field, a local resonant gap and 50% effective recycling, the available cascade falls through the current requirement at a footpoint separation of 0.7513 rad. Switching off photon splitting changes this by only 0.00003 rad in this weak-field apex zone. The crossing moves to 0.56–0.85 rad when the conversion length varies from 0.15 to 0.35 stellar radii.

A one-zone closure on one expanding flux tube, with explicit opacity, recycling and voltage assumptions. This is not a global twist ceiling for a real star.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011241/)

[Twisted magnetosphere geometry and opacity background](https://arxiv.org/pdf/2210.00104).
