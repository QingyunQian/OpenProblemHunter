# PC-7262 · Method and checks

I used a complex polynomial normalized to the unit circle as a low-variation but possibly discontinuous phase. The linearized moment map can be deficient, so ordinary smoothing followed by a linear correction is insufficient. I constructed localized first-order-null controls whose squares restore the missing directions, then used the resulting transverse zero for exact smoothing and polynomial approximation. I also checked the rescaled Jacobian in a deficient example.

[Official snapshot](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/77c28bcefd045112ec22c7644fff445d9d475602/data) · [Dated activity](trace/activity.jsonl)

Developed with Codex. This is one problem from a shared session.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
