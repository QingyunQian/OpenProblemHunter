# PC-2321 · Few-fermion tangent modes and impurity twists in finite boxes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2321) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** The sampled five- and nine-particle systems exhibit window-dependent momentum peaks. The off-grid K₀ data impose impurity twists. No flutter branch or frequency is established.

Finite boxes only. Independent twist, shell and continuum extrapolations remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9969#issuecomment-8115953083) discusses the limitation and motivates this revision.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 verify.py` with NumPy and SciPy. [Spectra and quench results](trace/check.txt).

## Sources

[Qu, Dolgirev, Demler and Shi](https://arxiv.org/abs/2209.10998), [published version](https://doi.org/10.1103/6syc-njc5).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9969#issuecomment-8115953083) · [Revised argument](proof.md)
