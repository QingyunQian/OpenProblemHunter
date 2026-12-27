# Work log for PC-10670

One low-barrier logical could leave other logical qubits available. The construction instead seeks a commuting set large enough to dephase the entire system. The odd-period calculation uses field components. Truncated local rings and a different Pauli orientation at different roots handle mixed periods. The time estimate uses a twisted commutator on the system and reference.

Run `python3 verify.py` with Python 3.10 or later. Eight exact regressions reconstructed the primitive paths and checked their syndrome, pairings and combined rank. The largest had 1,024 spins and 30 logical qubits. One regression changes the orientation between roots. These are finite tests of the algebraic construction.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
