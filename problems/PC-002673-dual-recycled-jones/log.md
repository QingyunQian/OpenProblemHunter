# PC-2673 development record

20 December 2026 UTC. The [start marker](trace/start.txt) records the problem at 11:22:48. We checked the question and the literature listed in [the model](proof.md), including the extensions proposed by Michimura et al. We specified synthetic maps and a locked operating point and implemented the reciprocal two-port and delayed sideband model. Tests at 11:25:54 and 11:26:07 compared coarse and fine transverse resolutions.

The [main run](check_output.txt) at 11:26:51–11:27:44 compared the full instrument to three reduced settings without retuning. The differing signs of the changes in phase and force motivated checking how much force one could hide in the null space of a phase monitor. The [independent force-coordinate calculation](diagnostic.txt) at 11:28:19–11:28:34 checks that construction. Both runs were repeated in a separate directory with matching stdout apart from wrapper markers and identical plot and CSV files.

[Selected development commands](trace/development.jsonl) include code creation, tests, the frequency sweep and the force diagnostic. The trace is partial. Remote host and working directory are masked. Scripts and data in this directory are the reproduction source. Codex, GitHub CLI and web literature searches assisted the work. Calculations ran on a remote CPU with four BLAS threads.
