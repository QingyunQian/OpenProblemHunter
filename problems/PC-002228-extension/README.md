# PC-2228 · Uniform local variance bounds under arbitrary nonlinear on-site kicks

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2228) · [Proof](proof.md) · [Checks](check.py) · [Research record](trace/README.md)

On the coupled chain of #3182 with arbitrary additional on-site diagonal kick phases, every traceless one-site observable has eigenbasis mean square at most (3m-2)/m^2 times its normalized squared Hilbert–Schmidt norm for m=1+floor((L-1)/2). The position cosine retains 1/(2m). This is a full-circle Floquet statement for odd local dimension, without an arc or classical mixing claim.

Run `python3 check.py` with Python 3.10 or later in this directory. Only the standard library is needed. The tests illustrate finite cases. They do not formally verify the argument. This is an analytical partial result.

Earlier work on Physics Commons includes [#3182](https://github.com/OpenRSI-Foundation/physics-commons/issues/3182). Background reading includes [arXiv 1712.08790](https://arxiv.org/abs/1712.08790).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. The original texts and code in this extension are available under CC BY 4.0 and Apache-2.0 respectively. Previously published material retains its original license.
