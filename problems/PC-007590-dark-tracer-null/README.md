# Intrinsic versus interaction-induced phantom crossing in DESI-era fits

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-7590](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7590) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

The source changes sign between a = 0.527 and 0.528. I restrict the sign-definite integral to [0.6,1] for a positive growing overdensity and give a weighted test across the crossing. The latter integrates a squared source times the contrast and avoids cancellation.

I credit the known gravitational degeneracy and interacting-vacuum decomposition. Distances, conserved-tracer clustering and lensing cannot distinguish this pair. The additional test requires an independently calibrated non-gravitational tracer of cold mass outside the original probe set.

## Sources and relation to previous results

No prior issue found. Beyond the known dark-fluid splitting I give an explicit crossing, exact number-tracer degeneracy and a signed integrated observable insensitive to matching the initial contrast.

[Dark degeneracy](https://arxiv.org/abs/1911.02618), [coupled dark matter discrimination](https://arxiv.org/abs/2609.19602), [apparent crossing](https://arxiv.org/abs/2604.02204).

[Kunz, The dark degeneracy](https://arxiv.org/abs/astro-ph/0702615) and [Wands, De-Santiago and Wang, Inhomogeneous vacuum energy](https://arxiv.org/abs/1203.6776).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
