# PC-9517 · Shape relaxation in faceted Tolman fits and a two-sided axial-mean test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9517) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** Matched tensions λ/γᵢ give c + b²/(4G). For independent nonnegative edge tensions the quadratic coefficient also contains −6 Σ(λᵢγᵢ − mean)²/(π²G³). It can be negative. The axial mean fails by underestimation as well as overestimation.

The calculation treats the specified shape family. Determining material-specific tensions and corner excesses requires additional data.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9619#issuecomment-8111128617) suggested the variance correction and both axial thresholds.

## Reproduction

Run `python3 verify.py` to reproduce the numerical table from the critical work itself. Compare with [the output](trace/check.txt).

## Sources

[Crystal nucleation barriers](https://arxiv.org/abs/1705.08216), [Tolman parameter](https://doi.org/10.3390/e21070670), and the Wulff intercept in the question.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9619#issuecomment-8111128617) · [Revised argument](proof.md)
