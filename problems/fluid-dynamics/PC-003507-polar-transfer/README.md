# PC-3507 · Downscale polar elastic transfer peaks at integer-pair creation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003507/)

An exact mode budget and a defect-conditioned measurement in two-dimensional, extensile, periodic polar Stokes turbulence. In 1,146 detected births and 1,132 deaths, the conservative flux around both kinds of event is positive. It is enhanced at birth and suppressed at death relative to continuing cores. This sign and ordering refer to the specified flow, localization and scales.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Run `python3 verify.py` with NumPy to analyse the five supplied `sNNN.bin.npz` files. To generate everything in a new folder use `sh regenerate.sh scratch` on Linux with GNU C++17, single-precision FFTW 3, Python 3, NumPy and SciPy. This takes about nine minutes on one CPU in the reference environment. Use a fresh scratch directory. Recomputed chaotic histories can differ across compilers or FFT libraries.

`polar.cpp n seed L zeta dt end saveInterval` writes consecutive raw frames to standard output, with the two Fourier components of the polarization in order. Each contains native complex64 values on NumPy's rFFT grid inside the strict circular cutoff, in row-major order. The text stream on stderr records time, mean squared amplitude and positive charge count. [Input hashes](inputs.sha256) identify the raw realizations used here. `python3 reduce.py n scratch/sNNN.bin` reads a raw file, recomputes the velocity and all transfers, and writes its compressed sibling. `verify.py scratch` reads these reductions. In each reduction `base` contains the seven scalar columns and two five-column filter groups labelled in the output. `events` contains frame index, class (0 birth, 1 death, 2 continuing), number of instances and the eight mean flux components in radius, process (advection or rotation), filter order.

## References

- [Venkatesh, de Graaf Sousa and Doostmohammadi, The interplay of polar and nematic order in active matter](https://iopscience.iop.org/article/10.1088/1751-8121/addb92), polar stresses and the open polar transfer question. The present stress includes the distortion term for energy balance.
- [Andersen et al., Symmetry-restoring crossover from defect-free to defect-laden turbulence in polar active matter](https://arxiv.org/abs/2209.10916), polar regimes and spectra.
- [Topological defects lead to energy transfer in active nematics](https://www.nature.com/articles/s41467-026-71853-7), related nematic mechanism.
- [Linearly stabilizing polar stress drives hyperchaos scaling with defects in active fluids](https://arxiv.org/abs/2612.00028), contrasting polar-stress mechanism in a contractile system.

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
