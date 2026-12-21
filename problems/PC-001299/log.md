# Work log for PC-1299

A low-cutoff reversal tests the assumption of positive nested dissipation. Separately, retaining gross damping and particle drive in the interval balance exposes a null direction that survives even exact net work measurements.

[Development record](research.jsonl) contains timestamps for the draft and verification, proof text, test inputs and output. Times on drafts are file modification times. This is a problem-specific excerpt of an AI-assisted investigation. It excludes chat history, private infrastructure and other problems.

The [CPU check](check.py) ran at 2026-12-19T19:36:41.175509+00:00. See the [saved output](output.txt). The mathematical argument requires expert review.

Net convergence is nonlinear inflow minus outflow in the specified band, location and averaging window. Equal additions to inflow and outflow leave it unchanged, just as equal additions to gross drive and damping leave net work unchanged. This comparison cannot recover gross cascade inflow or the origin of waves that may have propagated into the volume. Changing the species or beam partition can change gross drive. The two assigned budgets are algebraic examples of the test. Independent physical validation of the budget terms and their mapping to the MMS1 filter contrast remains open.
