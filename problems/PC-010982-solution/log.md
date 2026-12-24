# PC-10982 · Method and checks

The proposed routing already has disjoint activations at siblings. Fixing the parent externally would obscure its dependence on the rest of the graph. I instead expanded the intervention probabilities at fixed outputs and summed one signed factor at a sink. I checked small graphs independently through simultaneous fixed-point conflicts rather than the normalization expansion.

[Official snapshot](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/77c28bcefd045112ec22c7644fff445d9d475602/data) · [Dated activity](trace/activity.jsonl)

Developed with Codex. This is one problem from a shared session.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
