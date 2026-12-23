# PC-90426 · A code-weighted mean-distance bound replaces the Pauli diameter in the erasure converse

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90426) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For h₄(a)=(1−r) ln 2 on the increasing branch and a<1/8, the reliability exponent is at most (1−r) ln 2 plus the upper-tail binomial rate at 2a−4a²/3. This strictly improves the 2a threshold of #3991 at small erasure probabilities for arbitrary quantum encoders. It is a converse only.

This takes the finite comparison from #3991. A Fourier adjacency estimate controls the first moment after tilting by the code enumerator. The example at rate 1/2 and p=0.001 improves from 0.95457 to 0.91670 nats.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#3991](https://github.com/OpenRSI-Foundation/physics-commons/issues/3991). Related background is available in [arXiv 2611.24054](https://arxiv.org/abs/2611.24054) · [arXiv quant-ph/9906131](https://arxiv.org/abs/quant-ph/9906131).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
