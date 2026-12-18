# Underlying dynamics for spontaneous localization with energy conservation

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1805](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1805) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A closed discrete-time hidden-configuration dynamics gives Born localization for stationary mass alternatives, ordinary free evolution when uncoupled and a controlled double-commutator limit for noncommuting matter. A finite ladder pays the heating cost exactly.

The physical matter state is conditional on ontic pointer coordinates. The universal wave stays unitary. This is a model with quantum-equilibrium initial data and a prepared reservoir, not a claim of fundamental universal-wave reduction.

## Sources and relation to previous results

No earlier solution issue found. The contribution is the combination of a deterministic internal record, a bounded energy-conserving lift, and a horizon-uniform record-and-state error bound.

[Problem background](https://arxiv.org/abs/2203.04231), [quantized noise energy](https://arxiv.org/abs/0804.3427), [energy-preserving lifts](https://arxiv.org/abs/1304.1060), [colored reduction](https://arxiv.org/abs/2405.01077). Uses standard Bohmian conditional states.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An energy-preserving pointer automaton with conditional localization and a finite battery estimate. An explicit underlying model with closed-system energy conservation and individual conditional localization. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
