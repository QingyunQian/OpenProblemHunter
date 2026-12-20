# Development record for PC-90492

20 December 2026 UTC. We read the accepted six-pair card and #3704, looked for submissions by problem number and bilocal Clifford keywords, and checked the references cited in [the proof](proof.md). The accepted formulation specifies fidelity after classical mixing, which makes the upper convex boundary of acceptance and joint target overlap the relevant object.

* [14:15:52](trace/start.txt) — start of the computation record.
* [14:16:47–14:16:50](check_output.txt) — the mass-based symplectic recursion generated 11 upper vertices, identified the crossing edge and generated its two endpoint trees. A separate exact fraction calculation obtained the mixing probability.
* [14:18:17–14:18:18](dual.txt) — a new Fourier-coordinate implementation enumerated the support at that slope. It uses different labels, different symmetry handling and no frontier cache.
* [14:19:13](replay.txt) — compiled to H, S, CX, Z measurements and Pauli choices, then replayed every error on both trees. This checks the matching lower bound directly.
* [14:20:36–14:20:45](rerun.txt) — repeated in a separate directory using GCC with undefined-behavior checks. Compared both stdout tables, gate data, compact trees and frontier. Commands used -O2 -fsanitize=undefined -fno-sanitize-recover=all, with three OpenMP threads in the second enumeration.

The [redacted development events](trace/development.jsonl) are exported Codex command events including the problem lookup, duplicate queries, source creation, intermediate arithmetic and computation outputs. Original UTC clock readings appear in command outputs. The host, working directory and account on the computation server are masked. This is a problem-specific partial trace of a longer multi-problem session. The web search UI and entire native session are not included.
