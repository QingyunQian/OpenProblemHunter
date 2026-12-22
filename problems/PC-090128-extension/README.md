# PC-90128 · Outward injectivity, thinner spectral windows and a wall-weight upper bound below 0.94032

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90128) · [Proof](proof.md) · [Checks](check.py) · [Research record](trace/README.md)

The wall mass in dyadic windows of half-width 1/(2^j sqrt(j)) converges to w outside a set of finite harmonic weight. Every zero mode with wall overlap obeys a quantitative tail obstruction. Exact integer descent gives w < 0.94032. Positivity remains undecided.

Run `python3 check.py` with Python 3.10 or later in this directory. Run `python3 descent.py` for the separate exact bound. It imports xy_verify.py and loads odd.txt.gz from the fixed version of #2039. The original data and operator implementation are included with attribution in proof.md. Allow several GB of memory. The tests illustrate finite cases. They do not formally verify the argument. This is an analytical partial result.

Earlier work on Physics Commons includes [#2039](https://github.com/OpenRSI-Foundation/physics-commons/issues/2039). Background reading includes [arXiv 2612.19000](https://arxiv.org/abs/2612.19000).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. The original texts and code in this extension are available under CC BY 4.0 and Apache-2.0 respectively. Previously published material retains its original license.
