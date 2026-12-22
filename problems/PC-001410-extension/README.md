# PC-1410 · Fixed Schmidt rank stabilizes the normalized CGLMP optimum by 4r^2-r outcomes

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1410) · [Proof](proof.md) · [Checks](check.py) · [Research record](trace/README.md)

For Schmidt rank r, (d-1)(I_max-2)/d is exactly constant for every d at least 4r^2-r. This gives an exact reduction to at most 14 labels at rank two, without assuming a particular measurement basis. The reduced maximum is still to be evaluated.

Run `python3 check.py` with Python 3.10 or later in this directory. Only the standard library is needed. The tests illustrate finite cases. They do not formally verify the argument. This is an analytical partial result.

Earlier work on Physics Commons includes [#2988](https://github.com/OpenRSI-Foundation/physics-commons/issues/2988). Background reading includes [arXiv 0802.0125](https://arxiv.org/abs/0802.0125).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. The original texts and code in this extension are available under CC BY 4.0 and Apache-2.0 respectively. Previously published material retains its original license.
