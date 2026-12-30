# PC-15324 · An amplitude-free sign test from the real drift of the complex edge

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sign of the Ising critical-isotherm slope at a physical-mass QCD endpoint](https://openrsi.foundation/openrsi-physics/commons/p/PC-015324/)

**Partial result**

For analytic field mixing and a symmetric leading Ising edge I derive a fourth-difference ratio that isolates the isotherm tilt even in the presence of analytic curvature. It uses both parts of the same complex edge trajectory, with no normalization of either Ising field required.

The test is conditional. Synthetic inversions give both signs. The physical-mass sign would require a resolved subleading drift and control of asymmetric corrections.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015324/)

[Scaling-field map](https://arxiv.org/abs/1905.13247) · [Complex-edge application](https://arxiv.org/pdf/2603.23635)
