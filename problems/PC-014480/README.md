# PC-14480 · A regularized readout bound for approximate Linden-Winter constraints

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14480) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For every integer k≥1, the excess I(AB:C)−I(C:D) is at most I(A:B|D) + (k+1) times the sum of the two other defects and both regularized local readout losses, plus I(A:B|C)/k. This forces a positive extensive loss for any limiting violation.

The closed-face inequality follows for arbitrary quantum CD when A and B are classical, and more generally for asymptotically lossless collective local readouts. All three defects can be nonzero at each finite stage.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

There is no proof here that the readout losses vanish for general states. The auxiliary copies use classical conditioning only.

## Sources

[Linden and Winter](https://arxiv.org/abs/quant-ph/0406162), [Majenz](https://arxiv.org/abs/1810.10436), [Fanizza](https://arxiv.org/abs/2612.06097), [Koashi and Winter](https://arxiv.org/abs/quant-ph/0310037).
