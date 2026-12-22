# PC-90487 · Optimal one-use rank in the bulk and the critical window of qudit depolarization

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90487) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

The exact finite maximum of #4340 yields an extensive-rank crossover at fixed noise and a discrete finite-rank staircase within log(d)/d of half replacement. The statements concern one use, hence give capacity lower bounds only.

The exact finite formula in #4340 left the optimizing rank as an integer maximum. We derive its limiting extensive fraction and every transition of the bounded-rank staircase on the critical scale.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4340](https://github.com/OpenRSI-Foundation/physics-commons/issues/4340). Related background is available in [arXiv 2301.10132](https://arxiv.org/abs/2301.10132).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
