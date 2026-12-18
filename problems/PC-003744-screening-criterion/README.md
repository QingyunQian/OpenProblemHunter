# Relationship between the QCD moat regime and complex-phase spatial modulations near the critical endpoint

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3744](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3744) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

The full response requires both a real-axis extremum test and a physical-sheet residue and attenuation test. I derive a coincidence regime, separate all four possibilities in one CK-compatible family and give a near-endpoint criterion.

Analytic conditional diagnostics for static QCD correlators, not a determination of the physical QCD phase diagram. The effective family tests implications of symmetry.

## Sources and relation to previous results

No earlier issue found. I combine channel visibility and competing singularities with a common mixed family reaching a homogeneous critical endpoint.

[QCD moat](https://arxiv.org/abs/2412.15949), [correlations](https://arxiv.org/abs/2609.32563), [CK disorder lines](https://doi.org/10.1103/PhysRevD.91.054004).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A screening-sheet criterion and four regimes in one coupled critical-channel family. Conditions for coincidence and separation of the two screening diagnostics in the soft channel. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
