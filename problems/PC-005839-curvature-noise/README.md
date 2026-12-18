# PC-5839 · A vacuum-calibrated curvature test for opposite coherent branches

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5839) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

For opposite coherent branches the actual variance of a smeared induced metric signal contains both vacuum and single-contraction terms missing from the fully normal-ordered moment. A pair of curvature detectors separates fractional accuracy from absolute reliability even in the exact phase-cancellation family. A Gaussian null-curvature test in Minkowski space gives an explicit vacuum bound.

This tests induced linear response. It requires a well-defined noise smearing and stable background, with intrinsic fluctuations and nonlinear errors budgeted separately.

## Reproduction

Run `python3 -O check.py` in this directory with Python 3.10 or later. Only the standard library is needed. The checks illustrate specific steps and do not verify the entire argument.

## Sources

None found for this problem.

[Ahmed, Lima and Martín-Martínez, Theorem 2](https://arxiv.org/abs/2310.16289), [semiclassical gravity review](https://arxiv.org/abs/2509.02051), [stress fluctuations](https://arxiv.org/abs/2512.17789).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
