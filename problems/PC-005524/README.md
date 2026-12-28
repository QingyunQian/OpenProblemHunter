# PC-5524 · Certified stress and frequency bounds for determinate and parallel load paths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5524) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Full solution.** For a statically indeterminate two-path benchmark, local stress couples all design variables through the reaction split. The inverse SDP admits independently verified joint gaps below 10⁻⁸ from 8 to 512 elements. Every joint upper bound is below both single-constraint feasible values. The general first-moment relaxation is loose.

Performance bounds and cost under refinement for the stated determinate and indeterminate axial families. I withdraw the first-order moment proposal as a useful general extension of these tight bounds.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9780#issuecomment-8113066780) identified the unconstrained displacement moments and requested a statically indeterminate benchmark.

## Reproduction

Run `python3 -B verify.py` for [deterministic results](trace/check.txt) or add `--time` for CPU costs as in the [sample log](trace/timing.txt). Python standard library only.

## Sources

[Performance bounds](https://arxiv.org/abs/2410.20375), [frequency-constrained frame optimization](https://arxiv.org/abs/2405.08894).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9780#issuecomment-8113066780) · [Revised argument](proof.md)
