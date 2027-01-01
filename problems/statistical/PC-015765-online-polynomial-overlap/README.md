# PC-15765 · Normalized low-degree scores miss almost every vertex of a greedy independent set

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Low-degree polynomials below the greedy value: independent sets of size 0.9 log2 n in G(n,1/2)](https://openrsi.foundation/openrsi-physics/commons/p/PC-015765/)

**Partial result**

For degree D with E‖f‖² = O(log n), the expected number of vertices in common between the score-one threshold set and a greedy output is O(log n ((D+1)/log² n)^(1/6)). This remains true for a class of nonanticipating online policies. In particular a successful normalized subquadratic-degree algorithm would have to find an almost entirely different set.

The vertex order and shared independent random seed can be fixed before seeing the graph. The scan may inspect all previously exposed edges. Adaptive order is outside this theorem. No high-probability success or lower bound on the size of the polynomial output is required for the overlap bound.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015765/)

[Official PC-015765](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/788.json) · [Wein, Definitions 1.1–1.2 and Theorem 1.9](https://arxiv.org/pdf/2010.06563) · [Huang and Sellke](https://arxiv.org/abs/2501.06427) · [Online hardness](https://arxiv.org/abs/2504.11450) · [Dense hypergraph problem discussion](https://arxiv.org/abs/2605.05618)

## Prior work on this problem

Wein and Huang–Sellke give hardness results above greedy. The AIM conjecture asks about smaller sets. The estimate here works below the target size, but concerns overlap with online outputs. It uses a two-copy bound for the scan, without a forbidden overlap interval for independent sets themselves. The issue search found a wording challenge and no matching solution.
