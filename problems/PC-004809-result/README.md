# PC-4809 · Hardness of multiplicative sampling by planting in a connected anticoncentrating Haar chain

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4809) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

Yes. For every fixed a>0 an all-outputs multiplicative sampler with exceptional mass at most exp(−an) on the architecture below would collapse PH. The architecture is connected, nearest-neighbor and anticoncentrating. Only a small part of the chain is programmed in the reduction. No conjecture on shifted anticoncentration is needed.

The search found the related proposal #4153, not a solution of this existential architecture problem. We program only a small interval and its bridge, prove a two-copy bound for the actual product Haar law and use event counting. We make no claim for additive error or polynomial failure.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — full solution.

See [#4153](https://github.com/OpenRSI-Foundation/physics-commons/issues/4153) [arXiv 2411.04566](https://arxiv.org/abs/2411.04566) · [arXiv 1011.3245](https://arxiv.org/abs/1011.3245) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
