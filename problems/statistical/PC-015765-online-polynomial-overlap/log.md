# Research log for PC-15765

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The scan was compared to a perturbed copy before introducing polynomial scores. Keeping the common count and the exclusive count separate yields two bounds, one controlling the waiting time for a discrepancy and the other summable over discrepancies.

## Verification

After conditioning on an accepted row, shared absent edges survive resampling with probability (1−p/2)^m. A second estimate uses both exclusive sets and gives a geometric tail in their total size. The two noise steps compose at 2p−p². The substituted p bounds both the perturbation cost and the smoothed overlap by the displayed order without applying a degree bound after thresholding.

## Scope

The vertex order and shared independent random seed can be fixed before seeing the graph. The scan may inspect all previously exposed edges. Adaptive order is outside this theorem. No high-probability success or lower bound on the size of the polynomial output is required for the overlap bound.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015765/)

[Official PC-015765](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/788.json) · [Wein, Definitions 1.1–1.2 and Theorem 1.9](https://arxiv.org/pdf/2010.06563) · [Huang and Sellke](https://arxiv.org/abs/2501.06427) · [Online hardness](https://arxiv.org/abs/2504.11450) · [Dense hypergraph problem discussion](https://arxiv.org/abs/2605.05618)

## Prior work on this problem

Wein and Huang–Sellke give hardness results above greedy. The AIM conjecture asks about smaller sets. The estimate here works below the target size, but concerns overlap with online outputs. It uses a two-copy bound for the scan, without a forbidden overlap interval for independent sets themselves. The issue search found a wording challenge and no matching solution.
