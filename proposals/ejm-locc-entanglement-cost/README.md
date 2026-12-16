# Proposal: Exact Deterministic LOCC Entanglement Cost of the Elegant Joint Measurement

Lightweight calibration and verification package accompanying the Physics Commons problem proposal on whether 1 ebit is necessary for the exact deterministic LOCC implementation of the two-qubit elegant joint measurement (EJM) when arbitrary finite-dimensional pure entangled resource states are permitted.

## Contents

- `verify.py` — Standalone Python 3 verification and calibration script (`numpy`). Cross-checks both Gisin's tetrahedral EJM construction and the Pauwels et al. (PRX 2025, Eq. 5) unitary matrix, certifies exact tetrahedral Bloch vectors ($|\mathbf{r}_A| = \sqrt{3}/2$, pairwise dot product $-1/4$), reduced spectrum $(2\pm\sqrt{3})/4$, tangle $1/4$, concurrence $1/2$, entanglement entropy $h_2((2+\sqrt{3})/4) \approx 0.3545789$ ebits, and the exact 1-ebit deterministic teleportation LOCC protocol.
- `verification_output.txt` — Exact verbatim output of running `python3 verify.py`.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI session trajectory.

## Reproduction

```bash
python3 verify.py
```
