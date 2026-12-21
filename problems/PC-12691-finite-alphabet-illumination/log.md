# PC-12691 public work log

The record is scoped to this problem. Times in `events.jsonl` reflect file acquisition, draft snapshots and test execution. This is a research record, not a full agent transcript.

Literature search terms used — quantum illumination correlation to displacement microwave finite M photon counting exponent threshold thermal noise

None found.

Collective microwave readout using quantized return data, imperfect idler storage and a single photon-count threshold.

For quantized correlation-to-displacement combining I bound the finite-block symmetric error by $\exp(-ME)$ via one scalar mean-square distortion. Nine complex weight choices give $E>2.08$ times the matched coherent exponent at the stated parameter point. The receiver model requires collective storage and mixing, and the measured exponent remains open.

The derivation is in `submission/proof.md`. The executable check and its output are included separately. The GitHub all-state issue snapshot through #4822 and the official solution index showed no earlier matching solution at review time.

Search script snapshot at 2026-12-21T17:39:50+00:00 in [explore.py](submission/explore.py). An exploratory phase-only threshold scan motivated quantizing both components and using the squared projection inequality. The final proof uses a different alphabet and bound. Only the latter is used in the claim.
