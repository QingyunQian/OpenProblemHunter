# Validity of toroidal-mode cascade models for large-amplitude spherically polarized MHD turbulence

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-4210](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4210) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I separate the seven omitted transfer terms and bound their sum by increment norms for smooth filters. A solenoidal unit-strength field has strictly positive outward sharp-filter transfer while its toroidal truncation gives exactly zero.

The example is instantaneous. The signed budget and norm criterion apply to inertial-range averages in incompressible constant-density MHD. No universal flux fraction is assumed.

## Sources and relation to previous results

No matching solution issue found. I give an efficiency-dependent sufficiency test and an explicit transfer counterexample beyond the known polarization kinematics.

[Critical balance](https://arxiv.org/abs/2006.04677), [spherical nonlinear interactions](https://arxiv.org/abs/2110.11454), [constant-strength constructions](https://arxiv.org/abs/2206.07447).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An exact polarization budget and a finite-amplitude flux missed entirely by toroidal modes. Conditions for toroidal dominance and comparison with the missing finite-amplitude transfer. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
