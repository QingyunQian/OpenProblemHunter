# Controlled Hamiltonian truncation for gapped theories in three and four dimensions

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1504](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1504) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I give a finite UV occupation-basis prescription with separate computable error terms for excluded harmonics and omitted occupations. It controls ordered excitation gaps with degeneracies for a positive, spatially nonconstant mass deformation of the conformal scalar in both dimensions.

A nonperturbative Gaussian benchmark, allowing mode mixing. The construction uses this structure, and makes no claim about interacting QCD or the absolute vacuum energy.

## Sources and relation to previous results

No earlier submission found for this card. Free-field diagonalization is standard. The addition is an explicit joint harmonic and UV Fock cutoff certificate for the deformed low spectrum.

[Hamiltonian truncation background](https://arxiv.org/abs/2211.05772), [large-N progress](https://arxiv.org/abs/2507.22103), [3D truncation benchmark](https://arxiv.org/abs/2609.10670). Uses the Shale implementability criterion and min-max.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Two-cutoff UV Hamiltonian truncation with spectral enclosures in three and four dimensions. Existence and cutoff control for a specified UV CFT and gapped perturbation in each dimension, as distinct from the long-term QCD application. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
