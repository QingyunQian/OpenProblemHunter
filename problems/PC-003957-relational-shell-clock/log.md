# PC-3957 · Verification record

[Setup](trace/start.txt). The benchmark makes the two exterior emission intervals common to both packets. The two propagation delays can differ, so a test must move the endpoints with the clock and the two signal rays.

[Computation](check_output.txt). A nonlinear change of the time coordinate was applied to the linear-coefficient metric. The transformed null equation was integrated separately. The fixed-coordinate control gives a first-order discrepancy, while the discrepancy of the truncated linear rate from the unexpanded metric expression scales quadratically. The pointer test compares direct finite matrix evolution to the analytical marginal, rotates the source analysis basis, and tests concentration with increasing clock dimension.

[Proof](proof.md). The analysis separates weak-field, test-system, static-packet and clock-resolution approximations. It avoids representing a field evolution between arbitrary Cauchy embeddings.

[Selected command records](trace/development.jsonl) include the code and remote output with timestamps. The host alias and work directory are generalized. The trajectory is partial and lacks a complete native conversation export.

Added explicit environment states for resolved, identical and partially overlapping gates. Tracing them preserves the marginal and can remove the putative interference. The common analyser is conditional.
