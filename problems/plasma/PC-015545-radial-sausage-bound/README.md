# PC-15545 · A radial-profile bound on the trapped fast interpretation of V772 Ori

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Slow-mode sloshing versus sausage-mode interpretation of hydrodynamically modeled flare pulsations](https://openrsi.foundation/openrsi-physics/commons/p/PC-015545/)

**Partial result**

For a straight, transversely pressure-balanced tube with arbitrary radial structuring I prove $P\le 2\pi a/(j_{0,1}c_{s,\min})$ on the supersonic trapped sausage branch with a sub-external-Alfvén evanescent exterior. At the V772 Ori model size and a 10 MK interior floor this gives at most 4.56 ks versus the observed roughly 10.8 ks.

This excludes a class of fast interpretations at the sloshing-fit dimensions. It leaves other geometries, slow sausage modes, cool sheaths, leakage and the direct multi-channel comparison open. The stellar dimensions are conditional fit inputs.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015545/)

[Reale et al., stellar light curves and geometric inputs](https://arxiv.org/pdf/1802.05093) · [Finite-beta sausage context](https://academic.oup.com/mnras/article/534/3/1928/7760388)
