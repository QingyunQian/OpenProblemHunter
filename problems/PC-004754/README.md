# PC-4754 · A matched-resonance cavity benchmark with a 29.8 percent floor on local amplitude error

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4754) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For seven distributed molecular sheets between lossy Au mirrors, any common spectrum has at least 29.8% relative amplitude error despite matched collective peaks. The calibrated fit has 6.4% error when centered.

Local spectra, exact tolerance decomposition and a measured-dispersion versus frozen-mirror control benchmarked independently by field propagation.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Grids and site spectra at resonance](trace/check.txt).

Specified transverse plane wave and linear molecular sheets, normal incidence and bulk optical constants. No ab initio molecular parameters.

## Sources

[Collective-to-local context](https://arxiv.org/abs/2509.10111), [MaxwellLink](https://arxiv.org/abs/2512.06173), [dispersive mirror calculations](https://arxiv.org/abs/2601.16299), [Johnson and Christy Au](https://doi.org/10.1103/PhysRevB.6.4370), [data transcription](https://github.com/polyanskiy/refractiveindex.info-database/blob/master/database/data/main/Au/nk/Johnson.yml).
