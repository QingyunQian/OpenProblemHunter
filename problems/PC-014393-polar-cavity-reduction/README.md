# Self-consistent cavity modes in effective Hamiltonians for solids

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14393](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14393) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I derive a three-oscillator coupled sector for a specified constrained polar crystal from the microscopic charge displacement and grounded-cavity projections. Its low modes have distinct reshaped transverse profiles and a longitudinal component. The static susceptibility is 10/23 and the omitted response has an explicit bound.

The example uses a harmonic polar continuum with a constrained optical displacement. It is a microscopic model construction with specified charge and mass scale, not an empirical material fit. The active screening is counted once.

## Sources and relation to previous results

No earlier submission found for PC-14393. Dipole-gauge diagonalization is standard. I give a fully specified mode-mixing example with a static matching identity and omitted-pole bound.

[Fluctuation engineering](https://arxiv.org/abs/2604.08666), [cavity control beyond resonance](https://arxiv.org/abs/2603.18933), [electron-mediated phonon polaritons](https://arxiv.org/abs/2610.18999).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An exactly matched polar-crystal cavity Hamiltonian with joint longitudinal and transverse profiles. All requested matching, profile and screening conditions for one specified polarizable solid model. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
