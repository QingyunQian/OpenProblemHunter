# PC-1421 public work log

The record is scoped to this problem. Times in `events.jsonl` reflect file acquisition, draft snapshots and test execution. This is a research record, not a full agent transcript.

Literature search terms used — quantum illumination multi bin target ranging C to D collective receiver noisy idler loss

None found.

One-pulse microwave illumination with multiple orthogonal delay bins and one stored idler bank.

A passive receiver uses the smallest Gram eigenvalue of the heterodyne returns to create one output per bin with zero displacement in every incorrect bin. I give a finite-block error bound with explicit idler loss and a coherent homodyne comparator. This requires a laboratory ranging experiment.

The derivation is in `submission/proof.md`. The executable check and its output are included separately. The GitHub all-state issue snapshot through #5973 and the official solution index showed no earlier matching solution at review time.

The first million-mode bound did not improve on known-phase homodyne. Increasing bandwidth at fixed total energy and switching to a one-count decision reverses this comparison in the model. Both cases are retained in the check.
