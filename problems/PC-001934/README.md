# PC-1934 · Trapped thermo-optic modes and a strict growth identity for every oscillatory branch

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1934) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

With a repulsive index shift and diffusion to fixed-temperature mirrors, all nonreal exponents of the coupled photon and heat linearization have strictly positive real part. The example gives a dipole frequency 0.974249 times the trap frequency and amplitude growth 10943 per second.

A radial spectral equation and profile reconstruction for arbitrary parameters of the repulsive model, plus nine resolved branches at specified SI inputs.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Resolutions and profiles](trace/check.txt).

Single longitudinal mode, harmonic paraxial trap on a plane, no gain or loss beyond the specified thermal feedback. Numerical values are converged estimates. A diffusive continuum coexists with the discrete branches.

## Sources

[Thermo-optic equations and Table I](https://arxiv.org/abs/1710.01706), [low-mode cumulant comparison](https://arxiv.org/abs/1906.06214).
