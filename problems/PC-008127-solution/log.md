# PC-8127 · Method and checks

I considered an inward gradient argument on the boundary of the advance polytope. It can lose strictness at a tangent passage. Instead I maximize just on the boundary, remove the one collision, and move an extra vertex around the resulting base polygon. Equality for an interior insertion already solves the problem. At each duplicate I use a two-parameter rounding and a triangle inequality in the fully tangent case. I tested the winding and label calculation with nonconstant advances and repeated base circuits.

[Official snapshot](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/e5196e01eccd5c497b9ec73f8e0fe27a9a554a04/data) · [Dated activity](trace/activity.jsonl)

Developed with Codex. This is one problem from a shared session.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
