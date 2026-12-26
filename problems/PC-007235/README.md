# PC-7235 · Uniform absolute error for screened Wannier interpolation in sheets and bulk

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7235) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Screen the regular matrix first and restore the open electrostatic channel with its screened numerator. A Taylor matching condition controls absolute error uniformly up to the puncture. On two anisotropic model crystals the largest absolute near-origin error falls from 0.0938 to 9.39e-8 in 2D and from 0.347 to 1.94e-6 in 3D.

This treats monopoles, screened dipoles and the bounded angular terms together. Direct independent-particle perturbation theory and the full Hartree solve are compared with coarse-mesh interpolation at 48 off-grid momenta per dimension.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify.py` using NumPy and SciPy. [Recorded results](trace/check.txt) include maximum relative and absolute errors. Final digits can depend on numerical libraries.

The test uses two explicit insulating tight-binding crystals, not an experimental material. The general method needs regular-response blocks and either anchored derivatives or a factorization enforcing them. The model uses no separately supplied derivatives.

## Sources

[Partially screened interaction](https://arxiv.org/abs/2610.41091), [related microscopic dielectric interpolation for the Bethe–Salpeter problem](https://arxiv.org/abs/2611.00928), [DFPT background](https://doi.org/10.1103/RevModPhys.73.515).
