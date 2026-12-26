# PC-5449 · Method and checks

A test only on the projected diagonal would accept spurious minima for spikes between one and two. Instead I kept the off-diagonal signal couplings. Positivity becomes a scalar small-deviation event conditional on the transverse block. I first evaluated its exponential tilt, then retained the signal diagonal to obtain the joint count and minimized over it. Approaching the edge from above avoids a singular unregularized negative moment.

[check.py](check.py) integrates the semicircle log potential, minimizes the projected-curvature cost and independently optimizes the Gaussian tilt after integrating out that curvature. It tests exact determinant factorization and positive inertia against direct eigensolutions on 1,800 finite matrices and evaluates the mixed-field sign-change example in [the proof](proof.md). The rate calculation is analytic. These finite tests check algebra and numerical constants, without estimating a large-deviation tail by brute force.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/26dc5bb839fed06143ad3f3d34900aaf1905bc3a/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
