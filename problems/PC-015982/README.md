# PC-15982 · A static construction for two polarity-dependent STM peak positions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15982) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** A single static distortion with two curvature-sensitive transfer functions can reproduce two prescribed axial maxima while preserving the local integrated addition and removal weights. The illustrative profiles fail to account for the observed line shapes. I withdraw the node predictions for the experiment.

This addresses logical compatibility of the two positions only. No fit to either measured line shape or microscopic identification is claimed.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9902#issuecomment-8114987967) provided the Fig. 3(c) comparison, width sensitivity and rough fit assessment.

## Reproduction

Run `python3 verify.py` and compare [output](trace/check.txt). The script checks extrema, ideal Fourier grids, positive spectra, band integrals, the STM normalization and the signed identity.

## Sources

[Monolayer experiment, especially Figs. 2, 3 and 5](https://arxiv.org/abs/2403.16553), [published article](https://journals.aps.org/prx/abstract/10.1103/PhysRevX.14.041026), [comparison with a different setting and a dipole mechanism](https://www.nature.com/articles/s41467-024-52019-9).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9902#issuecomment-8114987967) · [Revised argument](proof.md)
