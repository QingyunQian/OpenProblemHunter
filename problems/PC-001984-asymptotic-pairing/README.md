# Realizing 3+1-dimensional supersymmetric-like vacuum-energy cancellation without boson-fermion mass degeneracy

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1984](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1984) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I give a class-specific obstruction using decaying asymptotic holonomy and two regulated symmetry estimates. It bounds opposite-parity multiplicity without assuming a convergent global charge, and quantifies the residual necessary for a spectral gap.

Conditional on stated boundary and quantum Ward hypotheses. Exact sharp-level pairing requires local discreteness or a compactness condition. The soft-continuum exception is explicit.

## Sources and relation to previous results

No earlier issue found. The obstruction separates asymptotic spin transport from regulated spectral pairing and exhibits the infrared compactness issue.

[Witten](https://arxiv.org/abs/hep-th/9409111), [problem background](https://arxiv.org/abs/2205.05708), [alternative signature](https://arxiv.org/abs/2208.02267).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A finite-radius Ward obstruction to unpaired massive levels on untwisted four-dimensional ends. The class-specific obstruction option, not an unconditional impossibility statement for every gravitational symmetry. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
