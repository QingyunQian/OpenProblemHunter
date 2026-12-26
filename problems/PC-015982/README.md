# PC-15982 · One static defect field can split the two STM wave numbers and predicts two nodes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15982) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

An explicit stable distortion with a curvature-sensitive tip channel gives two polarity-dependent, internally nondispersing peaks even in normalized conductance. I construct a nonnegative spectrum with each integrated half-weight fixed and derive a phase-sensitive test with two predicted nodes.

Does polarity splitting by itself require different dynamical carriers? This supplies a static countermodel and a joint test across signed Fourier maps.

## Reproduction

Run `python3 verify.py` and compare [output](trace/check.txt). The script checks extrema, ideal Fourier grids, positive spectra, band integrals, the STM normalization and the signed identity.

The peak locations are inputs estimated from the figures. The width is illustrative. This does not identify the actual microscopic carrier in the monolayer or fit raw images.

## Sources

[Monolayer experiment, especially Figs. 2, 3 and 5](https://arxiv.org/abs/2403.16553), [published article](https://journals.aps.org/prx/abstract/10.1103/PhysRevX.14.041026), [comparison with a different setting and a dipole mechanism](https://www.nature.com/articles/s41467-024-52019-9).
