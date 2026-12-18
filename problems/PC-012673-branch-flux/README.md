# Normalization of no-boundary probabilities for classical histories

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-12673](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12673) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I give a flux disintegration criterion and construct a positive section-independent probability in an expanding semiclassical branch with all conformal spectator harmonics. The limiting law is supported on negative-order Sobolev spaces.

The result is branch-relative at transport order, with fixed topology and cycle. Conservation does not choose relative normalization across unspecified sectors.

## Sources and relation to previous results

No prior submission found. The construction combines flux disintegration with a concrete consistent countably additive field limit and explains when normalization fails.

[No-boundary review](https://arxiv.org/abs/2303.08802), [normalization example](https://arxiv.org/abs/2605.05317), [classical universes](https://arxiv.org/abs/0803.1663).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Normalized history flux with infinitely many inhomogeneous no-boundary modes. Positive probabilities, overall branch normalization and section independence beyond homogeneous truncation. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
