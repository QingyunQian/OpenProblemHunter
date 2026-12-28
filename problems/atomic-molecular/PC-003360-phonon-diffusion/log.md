# Research log for PC-3360

## Public record

2026-12-28 UTC

- 10:22–10:26. Compared the actual harmonic Hamiltonian in arXiv:1306.5588, Eq. 5, with functional-integral polaron bounds. A lattice hopping projection would drop the original continuum motion. Kept it by conditioning on cell positions and summing lattice windings of the lifted Brownian paths.
- 10:26:15. Standard-library Python 3 single-thread remote check exited 0. Selected output from `python3 verify.py` follows.

      n 16000 A 0.2218934911 B 0.1137915339 P_lower 0.5110079914
      block 1.0 certificate 0.0161961609 sampled 0.0465847971
      finite-window coverage inequalities passed

- 10:27. Included a separate bulk-limit argument to avoid assuming a gapped dispersion. Checked the author line of the original source. The tests use a radial acoustic example and a square cell to check normalization and the positive bound. They do not estimate the Monte Carlo mass of the actual crystal.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

This resolves the stated harmonic-model step. The original fermion model, including effects outside the normal-process phonon Hamiltonian, and the liquid regime remain open.
