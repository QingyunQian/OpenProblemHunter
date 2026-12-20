# Work record for PC-2575

20 December 2026 UTC. [Start marker](trace/start.txt) at 11:40:50. We checked the problem, feedback and Gaussian bath literature and earlier submissions. The initial plan included covariance interpolation. The final general argument uses a direct dyadic decomposition of the exact ordered covariance, with weighted leakage through a downward-closed set.

[First run](check_output.txt) at 11:41:46–11:41:47 compared photon-count parity feedback to a fixed Hamiltonian and to a dephasing-rate substitution. We used an untouched reference and checked the reduced coherence in a separate drive-free limit. The numerical comparisons use sparse matrix exponential actions, independently of the analytical moment estimates. [Second run](weighted.txt) at 11:43:44–11:43:51 used weighted dyadic memory and a measurement-triggered echo with an analytic overlap. All simulations used remote CPUs.

[Selected commands](trace/development.jsonl) record searches, code, timestamps and raw outputs, with the remote host and working directory masked. This is a partial development trace. References and the precise scope of the comparison are in the [derivation](proof.md).
A repeat in a separate directory reproduced the weighted output. In the counting test one cutoff-16 discrepancy changed from 1.11e-15 to 1.74e-15, at roundoff level. Compare tiny distances with an absolute tolerance, not with relative accuracy.
