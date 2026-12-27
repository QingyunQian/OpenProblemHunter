# PC-15947 · A three-control vortex map with signed absorption, counter-rotation controls and held-out phase fits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15947) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

The driven annulus has rotation-selected gain as high as 5.29 on the scan. A Gaussian one-resonance cascade has median held-out relative complex error 0.468 and phase error 0.323 rad. Raw optical gain alone overestimates the selected window.

Whole numerical task for a chosen family. The code provides complex poles, optical reflection, gain bands and a cascade fit for eight backgrounds and two azimuthal pairs.

Finite annulus with a specified optical port. The conservative window requires negative interior absorption and counter-rotation contrast. The grid is finite. The fit tests coherent transfer, which cannot separately identify squeezing and attenuation.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3, NumPy and SciPy.

## References

[Fluid of light lecture notes](https://arxiv.org/abs/2512.14194), [rotating fluid superradiance](https://doi.org/10.1103/PhysRevD.109.105024), [waterfall resonances](https://doi.org/10.5802/crphys.278).
