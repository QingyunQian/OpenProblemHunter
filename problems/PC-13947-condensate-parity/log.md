# PC-13947 public work log

The record is scoped to this problem. Times in `events.jsonl` reflect file acquisition, draft snapshots and test execution. This is a research record, not a full agent transcript.

Literature search terms used — Bell condensates collective spin parity binning coarse resolution CHSH atom loss BEC optimal parity

None found.

Collective readout efficiency for a pair of fixed-size spinor condensates in the symmetric spin singlet.

The full parity correlation including every missed atom reduces to a two-by-two characteristic polynomial. At losses $\lambda_A/N,\lambda_B/N$ and angles $u/N$ it converges to an explicit asymmetric hyperbolic-sinc law. With 100 atoms per cloud, efficiency .9995 and four specified axes it gives CHSH above 2.24, conditional on the model and awaiting experiment.

The derivation is in `submission/proof.md`. The executable check and its output are included separately. The GitHub all-state issue snapshot through #4822 and the official solution index showed no earlier matching solution at review time.

Search script snapshot at 2026-12-21T17:33:59+00:00 in [explore.py](submission/explore.py). A root sweep in the symmetric-loss case found a crossover near .108 missed atoms per cloud. The argument derives the general unequal-loss limit, with a separate small-spin matrix check.
