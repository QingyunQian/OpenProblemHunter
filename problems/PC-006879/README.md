# PC-6879 · Upper-face Faraday noise with Gaussian and spin-diffusion correlations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6879) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** The uniform long-strip in-plane to normal noise ratio grows as 4π²(ξ/b)² for Gaussian correlations and as [9π²/(15−π²)] ξ/b for spin diffusion. Whole-film ratios at ξ/b = 1 on the finest mesh are 15.10 and 12.23 respectively.

A reciprocal London calculation including both face charges, maps on the pads and bridge and a three-mesh correlation test.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9961#issuecomment-8115950793) suggested the diffusion asymptote and the comparison to [Eq. (38)](https://arxiv.org/abs/2609.03059).

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Profiles and ratios](revised.txt). Map export is described in the proof.

## Sources

[EMF coupling and reciprocity, including Fig. 8 and the in-plane question](https://arxiv.org/abs/2609.03059).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9961#issuecomment-8115950793) · [Revised argument](proof.md)
