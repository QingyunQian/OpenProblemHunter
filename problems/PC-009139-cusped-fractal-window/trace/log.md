# PC-9139 · Research log

Brief summary of the PC-9139 workflow (22 December 2026 UTC). The redacted problem-scoped slice of the original Codex session rollout is provided in [`session_trajectory_redacted.jsonl`](session_trajectory_redacted.jsonl) (59 JSONL records), preserving the initiating prompt, tool calls, returned excerpts (`arXiv:1810.04489`, `arXiv:2209.05927`, Pohl's Oberwolfach report, Stratmann–Urbański, and `arXiv:math/0310364`), intermediate construction notes and the real-time revision restricting acceleration to parabolic runs, assistant progress notes, full proof drafting, and timestamps, with provider-encrypted internal reasoning blobs (`encrypted_content`), unrelated problems, credentials, and private host/path metadata removed.

## 04:00–04:02 UTC | Baseline and provenance

- Read PC-9139 and PC-11578. The former asks for every geometrically finite surface with funnels and cusps and arbitrary fixed strip width. The latter asks for fewer surfaces and a stronger exponent near the line. The GitHub all-state search for PC-9139 returned [0] after two transient EOFs. No matching solution was found in the official data.
- Web search "all geometrically finite Fuchsian surfaces strict transfer operator approaches Wabnitz Pohl cusps" led to arXiv:2209.05927. Opened that paper and Pohl's Oberwolfach extended abstract on fractal Weyl bounds. The exact Bergman domains for the Hecke maps in arXiv:1810.04489 alone do not cover general surfaces. Also opened Stratmann–Urbański on box dimension and Borthwick–Judge–Perry arXiv:math/0310364 on multiplicities.

## 04:03 UTC | Construction

Use a system of cuts from geodesic boundary to boundary and one cut from each cusp to a geodesic boundary. The only contacts of side intervals occur within a cusp pair. Accelerate **all** powers of a generator and keep the isolated hyperbolic one-generator Euler products separately. Use Poincaré distances in enlarged disks to thicken the real limit pieces so contraction holds even when a branch expands Euclidean derivatives. For arbitrary negative Re s use Taylor expansion in the reciprocal run length from n > T² and a Hurwitz zeta tail. Direct finite-rank approximation on disks in the output tube suffices. This avoids a shape assumption about components near cusps.

## 2026-12-22 04:03:59 UTC

Revision before final proof. Accelerating hyperbolic generators too would introduce artificial geometric-series poles in wide strips. Keep hyperbolic letters, including self-transitions, at unit length. Their paired intervals are disjoint, so their images stay strictly inside. Only accelerate the parabolic generators. Now the only continuation poles are real, and the pure hyperbolic cycles are included in the trace without separate correction. Checked the conjugacy convention and the determinant on possibly disconnected tubes using vanishing jets at the attracting fixed point.
