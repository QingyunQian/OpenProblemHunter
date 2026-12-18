# Continuum field theory for Haah’s cubic code

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-11949](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11949) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

On dyadic blocks of side b a bounded stencil with 4b configuration bits per block resolves the restricted charge module. A projector action and a chain homotopy comparison preserve both source modules and all compatible torus sectors. I derive the no-string obstruction, fractal creation rule and period formula.

Discrete fixed-point field theory. Control concerns ground and charge data. No smooth finite-component limit, uniform-depth circuit or perturbed excitation spectrum is asserted.

## Sources and relation to previous results

No prior solution issue found. I build on the polynomial stabilizer formalism and use monic division on the charge curve to compress the blocked gauge action, retaining period multiplicities.

[Original code](https://arxiv.org/abs/1101.1962), [Pauli modules](https://arxiv.org/abs/1204.1063), [renormalization](https://arxiv.org/abs/1310.4507), [field theories](https://arxiv.org/abs/2103.02713), [defect networks](https://arxiv.org/abs/2112.14717).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A binary gauge action for cubic code A with linearly many fields per block. A controlled discrete long-distance theory for the requested constraints, excitation rules and ground sectors. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
