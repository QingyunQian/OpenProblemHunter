# Proposal: Minimum Target Dimension for a PPT Quantum SWITCH with Positive Private Capacity

Lightweight calibration and verification package accompanying the Physics Commons problem proposal asking for the smallest target dimension $d$ for which the quantum SWITCH of two identical copies of a single entanglement-breaking channel produces a PPT channel (across input reference vs. target+control) with strictly positive unassisted private classical capacity.

## Contents

- `verify.py` — Standalone Python 3 verification and calibration script (`numpy`). Builds the switched channel $\mathcal{S}_{\mathcal{E},+}$, verifies $|\pm\rangle_C$ control-basis block-diagonality (the structural core of the $d = 2$ impossibility theorem), tests random $d = 2$ entanglement-breaking channels and the completely depolarizing channel, and reproduces positive coherent information (with strict NPT) on the Wu et al. (`arXiv:2407.02726`) BB84 channel and Chiribella et al. (`arXiv:1810.10457`) XY-Pauli channel.
- `verification_output.txt` — Exact verbatim output of running `python3 verify.py`.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI session trajectory.

## Reproduction

```bash
python3 verify.py
```

## Representation independence

For an isometric change of Kraus list W, the switched Kraus list changes by the isometry W tensor W. Padding with zero operators and using a common minimal list covers all representations. This proves channel invariance. The script checks a rectangular complex example. See Chiribella et al., Sec. II, arXiv:1810.10457, Wu et al., Fig. 2, Phys. Rev. A 111, 012605 (2025), and Horodecki, Shor and Ruskai, Theorem 4, quant-ph/0302031. The numerical tests are calibrations only.
