# PC-15327 · An acceptance singularity in two- and three-point freeze-out thermometry

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Hydrodynamic memory as the cause of the proton-cumulant freeze-out offset](https://openrsi.foundation/openrsi-physics/commons/p/PC-015327/)

**Partial result**

In a number-conserving Bjorken diffusion benchmark, the same dynamics gives a second proton factorial offset of 10.44 MeV while the third has no matching equilibrium temperature in the 30 MeV cooling interval. I derive an explicit acceptance-dependent zero of the equilibrium third-order response and separate it from the finite dynamical lag.

This is a non-Gaussian conserved-carrier benchmark. It diagnoses a failure of a common-offset inference, without fitting STAR or evolving a realistic energy and multi-charge fluid. The coefficients and rapidity acceptance kernel are illustrative.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015327/)

[Equilibrium inversion on hydrodynamic hypersurfaces, including acceptance and global baryon conservation](https://arxiv.org/pdf/2608.10238)
