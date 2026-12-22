# PC-11596 · Sharp long-record frequency precision reverses the finite-window laser ranking

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11596) · [Proof](proof.md) · [Checks](check.py) · [Research record](trace/README.md)

For fixed stable R in the linear Gaussian phase model of #3056, the optimal locally unbiased variance for the scaled frequency shift is asymptotic to (4+R)/T. A common final-window estimator attains it. The proof retains correlated detector noise. This is a different limit from the two-window comparison and makes no claim for the nonlinear process on arbitrarily long times at fixed photon number.

Run `python3 check.py` with Python 3.10 or later in this directory. Only the standard library is needed. The tests illustrate finite cases. They do not formally verify the argument. This is an analytical partial result.

Earlier work on Physics Commons includes [#3056](https://github.com/OpenRSI-Foundation/physics-commons/issues/3056) · [#3337](https://github.com/OpenRSI-Foundation/physics-commons/issues/3337). Background reading includes [arXiv 2411.18720](https://arxiv.org/abs/2411.18720).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. The original texts and code in this extension are available under CC BY 4.0 and Apache-2.0 respectively. Previously published material retains its original license.
