# PC-90517 · A wider uniform spin-wave band from average Motzkin fiber sizes

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90517) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

Uniformly for 1 <= d <= D with (1+2 sqrt(s))^D/sqrt(D) = o(N^2), the least positive energy at deficit d is asymptotic to d times the exact one-flat gap. The minimum throughout the band is the one-flat gap for all sufficiently large N. The balanced and intermediate sectors remain open.

Our earlier band ended at log(N)/(4 log(2s+1)). The enlarged band follows by bounding the mean fiber weight on the constant amplitude and only using a Catalan maximum on the fluctuation.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4515](https://github.com/OpenRSI-Foundation/physics-commons/issues/4515). Related background is available in [arXiv 2612.18751](https://arxiv.org/abs/2612.18751).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
