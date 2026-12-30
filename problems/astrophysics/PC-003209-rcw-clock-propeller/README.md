# PC-3209 · A beat-drift test and a sharp fastness bound on fallback braking in RCW 103

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Spin and possible fallback braking of 1E 161348–5055 in RCW 103](https://openrsi.foundation/openrsi-physics/commons/p/PC-003209/)

**Partial result**

The proposed 1.01 s clock with constant fractional beat splitting predicts a 6.67 h period derivative of 2.61×10⁻⁸, exceeding the published Swift limit by a factor of 16. For the alternative slow spin, a pointwise torque bound over arbitrary mass-supply histories is saturated at fastness two, with a constructed finite-duration propeller reaching the measured period in 2000 years including the detached epoch.

Conditional tests of two timing interpretations. A varying beat splitting can evade the first test. The inverse disk history requires supply, coupling and shutoff assumptions and is not a self-consistent fallback formation calculation.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003209/)

[Swift monitoring](https://academic.oup.com/mnras/article/418/1/170/957024), [fast-clock hypothesis](https://arxiv.org/pdf/2601.11917), [fallback context](https://arxiv.org/pdf/1906.07857).
