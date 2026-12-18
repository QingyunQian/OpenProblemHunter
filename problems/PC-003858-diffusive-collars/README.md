# Joint thermal and spectral stability of a two-dimensional quantum memory

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3858](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3858) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

Energy-neutral hopping acts everywhere. Pair creation and removal act on a fraction tending to one of the bonds. A stirring estimate gives entanglement fidelity tending to one through order L^(3/2)/log L, while the Hamiltonian has the usual static perturbation stability.

An engineered inhomogeneous bath with size-dependent collar layout. The thermal estimate is for this bath, not arbitrary perturbations of the dynamics.

## Sources and relation to previous results

No earlier solution found. A companion analysis studies a single recurrent source. Here the additional result is protection with extensive nucleation and the ordinary bath on an asymptotically full fraction of the sample.

[Local topological order](https://arxiv.org/abs/1209.5750), [Davies gap](https://arxiv.org/abs/2107.01628), [spectral stability](https://arxiv.org/abs/1001.0344).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A stable toric code with passive recovery under asymptotically full thermal coupling. Literal simultaneous static and thermal criteria with a local equilibrium bath of specified spatial geometry. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
