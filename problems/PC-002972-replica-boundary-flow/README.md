# Real-space renormalization-group framework capable of capturing replica symmetry breaking in finite-dimensional spin glasses

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2972](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2972) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For iid standard Gaussian edges in three dimensions, uniform field 10 and every finite inverse temperature at least one, I obtain one pure state and a deterministic pair overlap. A replicated boundary recursion retains every overlap coefficient and comes with explicit pressure and boundary error bounds.

This is a strong-field answer for the specified dimension and field allowed by the question. It leaves weak and zero fields open. The exact recursion is expensive.

## Sources and relation to previous results

No earlier solution found on this card. I use standard uniqueness tools, with a parity estimate for dependent influence bounds giving an explicit field certificate for the overlap-resolved recursion.

[Problem background](https://arxiv.org/abs/2302.05292), [related work](https://arxiv.org/abs/2502.21089). Uses the van den Berg–Maes disagreement-percolation construction, Gaussian Poincaré and the spatial ergodic theorem.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An exact replica block recursion and a contracting disorder bound in three dimensions. Controlled real-space construction and thermodynamic determination in a specified finite dimension and field, including arbitrarily low positive temperatures. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
