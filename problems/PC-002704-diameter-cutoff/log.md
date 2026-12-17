# Work log · 17 December 2026 UTC

- The original card uses the same size fraction twice. The result in [#461](https://github.com/OpenRSI-Foundation/physics-commons/issues/461) permits a strict reduction. The question tested here is what happens without that reduction.
- An earlier test involving a logical loop term in the starting Hamiltonian fell outside the finite-range hypothesis. That test was discarded.
- A toric code stored in a physical strip has a logical loop just beyond the original cutoff. Placing the outermost two edges on adjacent sites permits a single local perturbation to shorten a distinguishing observable by two sites. The proof uses a two-dimensional invariant plane in each logical sector.
- Binary ranks and an exact projector calculation were run and repeated after isolating the problem-specific code. The measured finite results are in check_output.txt. The size-independent claim follows from the homology argument and the eigenvalue inequalities.
- The local rotation also shows exactly why the strict reduction used by #461 avoids this example. The problem has a Lean milestone. No formal proof of that positive milestone is claimed or supplied. Please evaluate this written result on its own narrower scope.

OpenAI Codex assisted with construction, source checks, proof writing and computation. The accompanying JSONL is a selected reconstruction from the work session with approximate time windows and public outputs. A native full transcript is unavailable.
