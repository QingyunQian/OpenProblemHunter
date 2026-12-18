# Operational noninvasiveness for continuous weak Leggett–Garg measurements

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1822](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1822) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

Two independent randomized control arms estimate the noise-to-future-state term of the uninterrupted detector. I derive an error budget including misclassification, missed interactions, residual disturbance and sampling. A continuously monitored qubit predicts zero ideal audit difference and a finite-window primary excess above 0.45.

This is a control design with an explicit macrorealist ideal-negative premise and error-transfer assumptions. No assumption that the detector under test is noninvasive is used. The conservative sample sizes illustrate feasibility in principle. No experimental data are claimed.

## Sources and relation to previous results

No earlier solution found for PC-1822. Ideal-negative readout is established. The new control uses a randomized unnormalized null score and a separate terminal score to isolate the cross term at the actual weak-detector strength.

[Leggett–Garg review](https://arxiv.org/abs/1304.5133), [continuous velocity measurement](https://arxiv.org/abs/1605.09241), [higher-order correlations](https://arxiv.org/abs/2401.05246), [ideal negative measurements](https://pmc.ncbi.nlm.nih.gov/articles/PMC3272582/).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An independent terminal and ideal-negative audit of continuous detector cross terms. The requested independent control or counterfactual for continuous weak tests, with finite windows and an explicit budget against the violation. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
