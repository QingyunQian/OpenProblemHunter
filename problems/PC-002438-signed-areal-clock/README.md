# Rigorous mathematical conditions for quantum-gravitational avoidance of spacetime singularities

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2438](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2438) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

The prescription b(T) = √(T²+ℓ²) with ℓ > 0 is imposed in both the constraint and the curvature operator, already regularizing each classical trajectory at zero. In addition to the Chebyshev bound, Gaussian pairings yield a uniform power-law probability bound at fixed cutoffs.

I compare the signed-time and relational-observable calculation to the earlier hybrid loop/Fock treatment. The added Gaussian exponent depends on the state family and cutoffs. I do not derive the regulator from polymer quantization, remove it or assert uniform boundedness of all curvature expectations.

## Sources and relation to previous results

No earlier submission found. I give a reduced inhomogeneous example in which the logarithm of a curvature observable has a controlled quadratic representation.

[Singularities](https://arxiv.org/abs/2302.13047), [relational time example](https://arxiv.org/abs/2510.13175), [Gowdy quantization](https://arxiv.org/abs/gr-qc/0603006).

[Martín-Benito, Garay and Mena Marugán, Hybrid Quantum Gowdy Cosmology](https://arxiv.org/abs/0804.1098).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
