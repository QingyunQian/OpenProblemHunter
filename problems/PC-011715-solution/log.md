# PC-11715 · Method and checks

Using the same smooth Weyl coordinate on both sides makes it possible to switch the oscillatory rank displacement off while keeping weights fixed. I used the signed sum of the skipped levels to keep its exact residual instead of differentiating a staircase. The disk and the deleted radial rays give separate unweighted terms. The complex coefficients distinguish a genuine overlap with opposite phase from an isolated peak with similar power.

I checked the empirical recursion with an independent integer cell graph, first through k=128, then through 540. The large-window comparisons include the original rank interval and broader intervals to evaluate sensitivity. A smooth angular restriction at two coincident shells tests the attribution in C while keeping the horizontal coordinates unchanged. The low-window result is within the graph check. [Reproduction instructions](proof.md) and [comparison](graph.txt) are included.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/b660a080c47a0d799ed72b95a49377dcb710df90/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9235#issuecomment-8107190888). Partial separation of inversion, disk and centered terms with explicit off-frequency tests. The asymptotics of the original weighted wavenumber sum remain open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
