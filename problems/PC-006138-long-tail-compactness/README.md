# Conditions on pair potentials for macroscopic density convergence of ground-state configurations

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-6138](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6138) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For a hard-core planar potential with a linear well and sufficiently weak algebraic tail of exponent greater than six, I prove a uniform square-root diameter bound and compactly supported probability-density limits for every sequence of minimizers.

Sufficient hypotheses in two dimensions. Neither exact lattice crystallization nor uniqueness of the macroscopic shape is asserted.

## Sources and relation to previous results

No prior issue found. The addition is a dyadic estimate of the infinite tail by local star defects and a strict-superharmonicity connectivity argument.

[Crystallization review](https://arxiv.org/abs/1504.01153), [ground-state shapes](https://arxiv.org/abs/0909.0927), [square-lattice crystallization](https://arxiv.org/abs/1907.06105).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Macroscopic compactness for a positive-width planar well with an infinite attractive tail. Sufficient conditions for compact, bounded-density subsequential limits with no escaped mass. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
