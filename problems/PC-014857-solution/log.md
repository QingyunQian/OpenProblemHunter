# PC-14857 · Method and checks

I eliminated the half-space liquid before projecting onto transverse modes. This keeps the stress from the exposed substrate and lets the steady base drag be varied separately. Using the density primitive makes both the energy estimate and the torque response explicit. A Neumann lower comparison separates the slow pair from the rest in the numerical example. The frequency-dependent stress check tests the order of limits.

I projected onto 4 through 256 symmetric modes and checked the analytic stress matrix against an independent Hilbert-transform integral. Matrix convergence and pole visibility are addressed in the derivation. The computation illustrates a specified dimensionless damping ratio.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/05d43a36ad573bf21a18490c3fba42e02dedfc06/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9363#issuecomment-8108517422). The base-drag branch η = 1 assumes ν₁ = 1. General flow alignment requires solving for the nonuniform base and linearizing again.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
