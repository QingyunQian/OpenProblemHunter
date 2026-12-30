# PC-91357 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- 22:36–22:42. Consulted the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091357/) and [Alfonseca et al.](https://www.math.kent.edu/~ryabogin/ARSY.pdf). Checked the offset, the two independent centers and the absence of smoothness. A literature search on floating and buoyancy bodies, balls and rigidity identified the polytope comparison and half-density case.
- 22:42–22:43. Checked [Dann et al.](https://arxiv.org/abs/2605.09776), [Ryabogin](https://arxiv.org/abs/2102.01787) and the smooth Cauchy problem in [Bär et al., Theorem 3.2.11](https://arxiv.org/pdf/0806.1036). The latter is used only for smooth graphs. The fixed Lipschitz trace is handled by flux estimates and smooth approximation.
- 22:43:31–22:43:36. Ran the accompanying Python/SymPy verifier on one remote CPU thread with no arguments. The degree-one kernel was (1−t²)/2. Both Legendre identities were exact for degrees 0 through 24. The graph factor was 1−α|∇c|². Exact flux and ball tests passed. See [check.txt](check.txt).
- 22:44. Completed the all-mode proof including the displacement-density argument with prescribed smooth displacements on approximating graphs. Verified that neither an assumed coincident center nor a boundary trace theorem for nonsmooth Cauchy surfaces is necessary.
- 22:45–22:47. Independent review checked the change of variables in the cap integral, the exceptional harmonic, the sign of the current through the spacelike graph and the smooth approximations used for density. A clean run completed at 22:46:45 UTC and verified the kernel and flux identities. Rechecked the [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13199) and recent literature for overlap.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14291#issuecomment-8213729074) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/fccfa8bc52b8ae3ea81e703fcf4a8f7d18f6e8b0/problems/mathematical-physics/PC-091357-spacelike-caps). Added the redacted session export with timestamps and a reading guide. The mathematical claim, proof and verification program are unchanged.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
