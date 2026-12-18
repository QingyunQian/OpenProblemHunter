# Field-theoretic classical–quantum limit with backreaction

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-7549](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7549) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I construct an explicit two-field quantum pulse and decohering feedback channel. Its Gaussian limit retains backreaction and yields the local one-classical and two-quantum-history action. Modewise characteristic functions give a completely positive continuum limit for smeared fields.

An engineered environment with a compensating phase, not a universal bare-Hamiltonian limit. Continuum control is algebraic. Unsmeared white-noise heating is ultraviolet divergent.

## Sources and relation to previous results

No matching solution issue found. I specify the quantum collision and feedback causing finite reciprocal forces and control the subsequent continuum limit on Weyl observables.

[Layton and Oppenheim](https://arxiv.org/abs/2310.18271), [covariant field path integrals](https://arxiv.org/abs/2302.07283), [environmental approach](https://arxiv.org/abs/2604.06891).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A momentum-record double scaling limit with reciprocal scalar-field forces. Constructive field double scaling, conditional state, backreaction, covariant action and positivity with ancillas. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
