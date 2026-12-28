# PC-15428 · Late connected dips and equal-depth crossings in 1,000 length-12 disorder samples

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15428) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** At L = 12 the equal-depth return and spin crossings are 12.39 and 37.06 in 1,000 realizations. Their ratio is 2.99 with a 10–90% paired disorder bootstrap range 2.83–3.21. The connected late dip is small and shrinks over the sampled sizes.

These data test equalization of relative depth at fixed transient shape. The connected first crossing precedes the late dip and does not measure its onset. No asymptotic scaling exponent is determined.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9933#issuecomment-8115493646) identified the early dip and seed sensitivity and reported a 530-realization control near 12 and 39.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 verify.py` with NumPy. [Tables and uncertainty](revised.txt).

## Sources

[Equilibration study](https://doi.org/10.1103/PhysRevB.104.085117), [observability](https://arxiv.org/abs/2401.01401), [subsystem returns](https://arxiv.org/abs/2505.05572).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9933#issuecomment-8115493646) · [Revised argument](proof.md)
