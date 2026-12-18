# Rigorous mathematical conditions for quantum-gravitational avoidance of spacetime singularities

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2438](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2438) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For a polarized Gowdy wave sector with massless scalar I give a classical curvature blowup, a regulated canonical clock constraint, unique physical evolution, a reconstructed Ricci operator and a uniform logarithmic tail bound for incoming Gaussian packets.

A consistent finite Fourier sector with fixed global data and a chosen positive inverse-area scale. This is a sufficient quantization-dependent result, not a regulator removal theorem.

## Sources and relation to previous results

No earlier submission found. I give a reduced inhomogeneous example in which the logarithm of a curvature observable has a controlled quadratic representation.

[Singularities](https://arxiv.org/abs/2302.13047), [relational time example](https://arxiv.org/abs/2510.13175), [Gowdy quantization](https://arxiv.org/abs/gr-qc/0603006).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A uniform Ricci-tail criterion in a canonical inhomogeneous signed-area model. Sufficient conditions on a specified canonical quantization and semiclassical state class across a classical endpoint. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
