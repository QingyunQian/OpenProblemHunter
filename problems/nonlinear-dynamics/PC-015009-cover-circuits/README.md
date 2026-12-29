# PC-15009 · A cover and circuit criterion for compact manifolds admitting minimal maps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015009/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A compact manifold admits a minimal continuous self-map exactly when the root survives the pruning of a countable tree built from the intersection graphs and refinement maps of any shrinking sequence of finite closed covers. Each node is checked by finite graph operations. The construction applies to nontriangulable manifolds, boundary, disconnected spaces and noninvertible maps.

This is a necessary and sufficient topological criterion with countable ordinal pruning. It need not give a finite-time decision procedure or a list of geometric types. Run `python3 -B verify.py` for tests of the finite graph rules.

## Sources and scope

- [Shimomura, Graph covers and ergodicity for 0-dimensional systems](https://arxiv.org/abs/1506.06515) provides context on graph covers and minimal Cantor systems. The criterion below starts with a prescribed space of arbitrary dimension and permits overlapping closed cells.
- [Gomes, Martinchich and Potrie](https://arxiv.org/abs/2504.03425) give obstructions in hyperbolic dimension three under additional dynamical hypotheses. We give a topological test without assuming a candidate self-map, invertibility, smoothness or a specific manifold geometry.

Text and data CC BY 4.0. Code Apache-2.0.
