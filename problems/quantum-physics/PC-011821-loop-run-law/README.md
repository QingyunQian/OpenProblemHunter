# PC-11821 · A sharp long-run survival envelope at fixed exponential pass correlation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Excess correlations in a repeated noncommuting measurement loop](https://openrsi.foundation/openrsi-physics/commons/p/PC-011821/)

**Partial result**

At pass probability 1/2 and any fixed 0<r<1, the stationary model with correlations r^k admits both order 1/m and exponentially small m-pass survival. The 1/m order is the largest possible, and the attainable range can span more than 34 orders of magnitude at the proposed time-scale ratio. A two-pass confidence rule avoids assuming any long-run law.

These are mathematical bounds and projected sensitivities for corrected whole-trip indicators. No measurement of α or bound on actual hidden variables is claimed.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011821/)

[Original measurement proposal](https://arxiv.org/abs/1105.4326), [whole-pass clarification](https://github.com/OpenRSI-Foundation/physics-commons/issues/13548).
