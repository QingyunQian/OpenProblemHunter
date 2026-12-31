# Active memory follow-up · PC-3993

The [previous memoryless calculation](https://github.com/QingyunQian/OpenProblemHunter/tree/40301f4a9e384fa246c44e001de56182592ba4fe/problems/quantum-information/PC-003993-two-frequency-swap-buffer) in [#15703](https://github.com/OpenRSI-Foundation/physics-commons/issues/15703) established the two-colour timing law. The new protocol uses a real-time release decision before interference, a different estimator, branch-resolved rates and a local calibration procedure. Its hardware specifications differ from the benchmark.

[Steps, revisions, input and timestamps](trace/session.md) · [Output](check_output.txt)

A switched 400 m loop holds the first relay photon for 2–8 µs until an independent pair-ready flag commands retrieval. Across two 1 km links it transfers two 2 GHz windows spanning up to 42 GHz and gives 439.76 nominal fourfolds/s, 2.454 times the best preset release with the same switch and opportunity budget. Matching opposite directions by storage time gives a conditional 99% clock error below 0.584 ps for 160000 matched pairs per frequency.

This solves the theoretical construction under the stated channel model. The demonstration is synthetic. Event-ready sources, gate quality, dispersion equalization, 2 ps detector jitter, clock stability, relay metrology and residual link asymmetry are explicit requirements. I have no experimental confirmation that the combined design meets them. The matched comparison fixes one first-source attempt per frame, allowing multiple second-source attempts.
