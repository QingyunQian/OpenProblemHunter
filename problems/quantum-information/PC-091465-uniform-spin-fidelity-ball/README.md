# PC-91465 · A parent-independent fidelity ball for every rotationally covariant channel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can rotationally covariant spin noise decrease fidelity-based total anticoherence?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091465/)

**Partial result**

For every $7\le t<N$ and every covariant CPTP map the desired inequality holds if $\|(t+1)R_t\rho-I\|_{\rm HS}\le 1/[16(2t+1)t(t+1)]$. It is strict for a noncentral marginal and a nonidentity channel in this ball. The proof compares the loss of squared multipliers with the movement after a possible spin reversal, uniformly in the parent size.

This covers all noise vertices on a small explicit ball. The unrestricted input-state question remains open.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091465/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13440)

[Denis et al.](https://arxiv.org/abs/2605.29436) · [Companion proof, §§1–2](https://raw.githubusercontent.com/aenictusGitHub/mixed-spin-anticoherence/598ab874dfa5c1d492c67c2960e4dd44e3ded3b6/su2-order-six-monotonicity/proof.pdf) · [Quadrupole result](https://github.com/OpenRSI-Foundation/physics-commons/issues/15469)
