# PC-9194 · Method and checks

I started from the one-period displacement in the question, and used squared radius to keep the Gaussian density variation bounded on each test annulus. The leading angular equation becomes isochronous. I kept the next two orders and found a logarithmic frequency correction. Iterating a finite interpolation for about s² periods restores a fixed twist. The exact flux calculation is needed in the invariant-curve step. I checked the implied modulation with a nonstationary three-shell wave. At s=192 the numerical discrepancy exceeded an initial 0.04 diagnostic. Extending to s=1536 reduced it to about 0.0304 at both integration steps. No finite-time estimate enters the proof.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/b4f38f02ab72a2f59057f2c90275d6a81bad71fa/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
