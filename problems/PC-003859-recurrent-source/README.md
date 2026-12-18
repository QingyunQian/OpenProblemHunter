# Two-dimensional quantum self-correction from an entropic bottleneck

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3859](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3859) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A spatially restricted energy-changing coupling and unrestricted hopping give primitive local thermal dynamics with a constant barrier. The fraction of dangerous departures is O(1/log L) even with collisions. A separate readout bound gives high fidelity through order L squared over log L.

Inhomogeneous kinetic selection rules are essential. Static spectral stability is for the Hamiltonian. The lifetime proof does not cover arbitrary perturbations of the bath or Hamiltonian.

## Sources and relation to previous results

My related [#3144](https://github.com/OpenRSI-Foundation/physics-commons/issues/3144) uses extensive nucleation and bounds the finite-time spread. Here a different source geometry gives a bound even on eventual escape before return, via the recurrence of a stirring label. No earlier result for this card found.

[Local topological order](https://arxiv.org/abs/1209.5750), [energy barrier bounds](https://arxiv.org/abs/1601.01324), [entropic code](https://arxiv.org/abs/2602.16777), [spectral stability](https://arxiv.org/abs/1001.0344).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An ergodic toric-code bath with a recurrent source and vanishing escape rate. Existence under specified local thermal dynamics, with static stability, bounded energy path and final recovery. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
