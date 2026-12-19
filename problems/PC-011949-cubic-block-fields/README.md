# Continuum field theory for Haah’s cubic code

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-11949](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11949) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

The binary action uses 4b configuration bits per block of side b. Exact retention of the full dyadic torus ground space without auxiliary global registers requires at least 4b−2 qubits per site when a single coarse site is allowed. Even a fixed larger dyadic coarse period forces unbounded on-site dimension.

The translation-module method is established work. Haah’s bifurcation RG gives A plus b−1 copies of B using 4b−2 qubits and has a stronger local-unitary equivalence. This alternative provides a direct bounded-stencil multiplication matrix and binary action. It does not give a scale-independent field theory.

## Sources and relation to previous results

No prior solution issue found. I build on the polynomial stabilizer formalism and use monic division on the charge curve to compress the blocked gauge action, retaining period multiplicities.

[Original code](https://arxiv.org/abs/1101.1962), [Pauli modules](https://arxiv.org/abs/1204.1063), [renormalization](https://arxiv.org/abs/1310.4507), [field theories](https://arxiv.org/abs/2103.02713), [defect networks](https://arxiv.org/abs/2112.14717).

[Haah on polynomial modules](https://arxiv.org/abs/1204.1063) and [bifurcation renormalization, Eq. (3)](https://arxiv.org/abs/1310.4507).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
