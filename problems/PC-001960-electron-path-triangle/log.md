# PC-1960 public work log

The record is scoped to this problem. Times in `events.jsonl` reflect file acquisition, draft snapshots and test execution. This is a research record, not a full agent transcript.

Literature search terms used — electron entanglement nanophotonic environment decoherence shared mode quantum eraser witness

None found.

Minimum number of coherent paths for the second electron in a single-pass controlled mediator architecture with no optical herald.

Any two-path final controlled unitary yields a separable electron pair after tracing a previously correlated mediator. I give a two-by-three vacuum displacement protocol with a negative partial-transpose witness at arbitrarily weak nonzero coupling. The distinction is exact for this architecture, with microscope implementation open.

The derivation is in `submission/proof.md`. The executable check and its output are included separately. The GitHub all-state issue snapshot through #5973 and the official solution index showed no earlier matching solution at review time.

The [initial parameter scan](submission/explore.py) and its [recorded output](submission/explore.txt) precede the final verification. Only the scoped results in the proof are claimed.

## Noisy mediator extension

The initial [thermal scan](submission/thermal_scan.py) and its [output](thermal_scan.txt) tested an unscaled pair of triangles with a transmission-dependent witness. Its leading coefficient agreed at three initial thermal variances. The finite-coupling examples include failures of that witness for hot modes. The [extended proof](submission/channel.md) instead scales the first triangle and fixes the witness, allowing anisotropic noise. The second test includes a separate circuit simulation.

Search terms included controlled displacement, free-electron entanglement, thermal mediator, Gaussian entanglement breaking and three coherent states. The sources on Gaussian classification and optical benchmarking are listed in the extension. The all-state Physics Commons search still returned only the original #6003 on this problem. Event times for the extension are file snapshots and test outputs. This remains a scoped public record.
