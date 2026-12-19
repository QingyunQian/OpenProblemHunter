# Rate dependence of stress and strain propagation from one shear transformation

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1907](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1907) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

For two Fourier orientations I separate the decay due to renewal from that due to substrate drag. The pair of normalized shear signals identifies λ and G/ζ in the ideal model, with explicit bounds for relative measurement errors.

The model prescribes λ = 1/τ₀ + |r|/γ_c. The new angular restrictions can test this input. No independent calibration, off-center comparison or validation of the rate law in an actual particle glass is supplied.

## Sources and relation to previous results

No earlier submission found. Starting from the diffusive regime studied by Puosi, Rottler and Barrat, I give a matched intervention, a rate-dependent renewal closure and distinct stress and strain predictions.

[Single-event elastic response](https://arxiv.org/abs/1402.1474), [plastic response](https://arxiv.org/abs/1606.08745).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
