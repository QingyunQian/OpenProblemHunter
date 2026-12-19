# Flow timescale that sets the onset of polymer drag reduction

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-13290](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13290) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

For matched zero-shear viscosity I express the fixed-flux tangent response by a signed history integral. A block-strain example has a finite Hookean mean only below a threshold strictly smaller than the typical coil-stretch threshold. I give a conditional root bracket using finite histories.

I withdraw the onset prediction. No pipe or channel dataset has been analyzed. Neither the stress convergence condition nor the simple zero is shown at onset. The detection shift and the single-scale comparison apply only inside the response domain with a uniform remainder. Actual rate-setting motions, Reynolds-number intervals and the finite-extensibility crossover are open.

## Sources and relation to previous results

No matching solution issue found. I combine the conformation history with a pressure-gradient sensitivity and distinguish detectability from the stretch and sign thresholds.

[Review of polymer drag reduction](https://arxiv.org/abs/1912.11524).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
