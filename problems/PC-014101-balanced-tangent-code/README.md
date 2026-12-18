# A near-flat quantum code satisfying modified entanglement equilibrium

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14101](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14101) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

The first-order geometric and matter entropy derivatives cancel exactly on every finite cut of a specified family. Isotropic link sampling and a local improved matter energy yield the linearized spatial Hamiltonian constraint for arbitrary compact conformal profiles.

The lattice matter energy includes a designed local improvement. The answer uses two spatial dimensions, a weak-gravity limit and a specified tangent sector, without claiming Lorentz covariance.

## Sources and relation to previous results

No earlier submission found. The construction matches even the input entropy derivative, fixes the local improvement once, and tests the constraint for all planar cuts.

[Modified equilibrium](https://arxiv.org/abs/2112.00199), [Radon construction](https://arxiv.org/abs/1712.02803), [state-dependent codes](https://arxiv.org/abs/2603.13475).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A balanced approximate link code for all planar cuts and the spatial scalar constraint. The explicit approximate code, entropy identity and spatial Hamiltonian constraint for the indicated tomographic cuts and variations. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
