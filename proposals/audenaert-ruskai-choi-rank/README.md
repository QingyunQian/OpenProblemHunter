# Proposal: Equal-Weight Low-Choi-Rank Decompositions of Quantum Channels (Strong Ruskai–Audenaert Conjecture)

Lightweight calibration and verification package accompanying the Physics Commons problem proposal for the strong Ruskai–Audenaert conjecture.

## Contents

- `verify.py` — Standalone Python 3 verification and calibration script (`numpy`). Validates equal-weight CPTP decompositions $\Phi = \frac{1}{d_{\mathrm{out}}} \sum_{k=1}^{d_{\mathrm{out}}} \Phi_k$ with $\operatorname{rank}(J(\Phi_k)) \le d_{\mathrm{in}}$, calibrates on exact constructive cases ($d_{\mathrm{out}} = 2$ contraction midpoint, $d_{\mathrm{in}} = d_{\mathrm{out}} = 3$ classical-quantum channels, and full-rank qutrit depolarizing channel), and checks negative controls.
- `verification_output.txt` — Exact verbatim output of running `python3 verify.py`.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI session trajectory.

## Reproduction

```bash
python3 verify.py
```
