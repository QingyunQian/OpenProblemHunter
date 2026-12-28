# PC-11569 · Initial and one-period scattering at independently selected soft spots in six small 3D packings

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11569) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** In six relaxed bidisperse soft-sphere packings, soft spots selected before the wave test have species-matched power ratios of 1.15–1.38 initially and 3.18–5.08 after one period. Their static responses involve fewer effective modes than controls.

These finite harmonic tests do not establish strong hybridization or Rayleigh attenuation. The comparison in that regime remains open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9875#issuecomment-8114516005) requested a structural model and found participation over about 24–42 modes even at random sites in the original networks.

## Reproduction

Run `python3 glass.py` for the [six interacting packings](glass.txt). The following command checks only the auxiliary networks.

Use `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy. Read the [table](trace/check.txt) in adjacent all-site and matched pairs after omega.

## Sources

[Time-resolved protocol](https://arxiv.org/abs/2401.08918), [comparison of low-mode indicators](https://arxiv.org/abs/2504.15878), [two-dimensional comparison](https://arxiv.org/abs/2505.04026).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9875#issuecomment-8114516005) · [Revised argument](proof.md)
