# PC-5433 · Low-cost crystal compatibility and finite-time samples at 126 and 504

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5433) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** Ordered starts can retain high order at both sizes. Uniform starts produce lower peak fractions at 504 in the sampled runs. A local-volume calculation permits low-cost ordered configurations at 504.

Equilibrated size contrast and the relative ordered and disordered weights are undetermined.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9871#issuecomment-8114313150) discusses the limitation and motivates this revision.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy. [Full ranks and trajectories](trace/check.txt).

## Sources

[Zhang, Stillinger and Torquato, Fig. 13 and Appendix A](https://arxiv.org/abs/1508.04749), [stacked sliders](https://arxiv.org/abs/1508.04728).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9871#issuecomment-8114313150) · [Revised argument](proof.md)
