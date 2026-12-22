# PC-90169 · Exact privacy threshold for the reciprocal coherent relay family under diagonal coding

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90169) · [Proof](proof.md) · [Checks](check.py) · [Research record](trace/README.md)

For all reciprocal unitaries and arbitrarily correlated diagonal signal encodings, blocklength cannot overcome the PPT obstruction at n at most nine per side. The precise condition for positive private information is alpha + beta + 3 alpha beta < 1, with alpha and beta the stay-to-cross odds. Ten indices per side suffice in this class. The unrestricted minimum dimension remains between 3 and 39.

Run `python3 check.py` with Python 3.10 or later in this directory. Only the standard library is needed. The tests illustrate finite cases. They do not formally verify the argument. This is an analytical partial result.

Earlier work on Physics Commons includes [#2209](https://github.com/OpenRSI-Foundation/physics-commons/issues/2209) · [#2841](https://github.com/OpenRSI-Foundation/physics-commons/issues/2841). Background reading includes [arXiv 1810.10457](https://arxiv.org/abs/1810.10457) · [arXiv quant-ph/0304127](https://arxiv.org/abs/quant-ph/0304127).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. The original texts and code in this extension are available under CC BY 4.0 and Apache-2.0 respectively. Previously published material retains its original license.
