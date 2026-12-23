# PC-90547 · A reflected central splice lowers the LABS parity overhead coefficient to 9.5

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90547) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For the LABS parity network, limsup (C_N−card(S_N))/N is at most 9.5, improving the 10.5 in #4919. The construction restores the identity with fixed wire labels. The sharp overhead remains open.

The sweeps in #4764 and #4919 gave coefficients 20 and 10.5. Removing both last anchor changes requires a different ordering and an exceptional boundary basis exchange. The adapted generator restores fixed wire identities. The replay includes an independent expansion of the target set.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4764](https://github.com/OpenRSI-Foundation/physics-commons/issues/4764) · [#4919](https://github.com/OpenRSI-Foundation/physics-commons/issues/4919). Related background is available in [arXiv 2509.10070](https://arxiv.org/abs/2509.10070).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
