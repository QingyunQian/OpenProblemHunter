# PC-1652 · A screened infrared law and variable polar turbulence spectra

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001652/)

An exact propagation factor and 16 two-field simulations separate an infrared power from the slopes seen through screening, the spectral peak and its decay. The comparison varies activity, alignment and self-advection separately within defect-producing planar turbulence with fixed substrate friction.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Run `python3 verify.py` with NumPy on the included `curves.npz`. To reproduce on one CPU run `sh regenerate.sh scratch` in this directory, with GNU C++17, single-precision FFTW 3, Python 3 and NumPy. Allow about 15–20 minutes. `spectra.cpp` takes grid size, seed, box side, activity, step, final time, save interval, alignment, and self-advection. It prints time, mean squared polarization, positive defect count, magnitude of mean polarization, then the kinetic-energy sum on each radial shell. The NPZ arrays are the full numeric contents of these tables, keyed by the original file stems. [Hashes](spectra.sha256) identify the text streams before compression. FFT libraries and floating point differences can change the long chaotic trajectories. `python3 verify.py scratch` accepts regenerated text tables.

## References

- [Active Turbulence](https://arxiv.org/abs/2104.02122), motivation and polar versus nematic hydrodynamics.
- [Andersen et al., Symmetry-restoring crossover from defect-free to defect-laden turbulence in polar active matter](https://arxiv.org/abs/2209.10916), polar regimes and spectra.
- [Scaling regimes of active turbulence with external dissipation](https://arxiv.org/abs/2101.11570), influence of the environment on nematic spectra.
- [Intermittency, fluctuations and maximal chaos in an emergent universal state of active turbulence](https://arxiv.org/abs/2207.12227), one-field comparison.

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
