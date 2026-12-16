# Proposal: Exact Tensorization of the Qudit Depolarizing Logarithmic Sobolev Constant

Lightweight calibration and verification package accompanying the Physics Commons problem proposal on exact tensorization of the 2-logarithmic-Sobolev constant for $d$-dimensional generalized depolarizing quantum Markov semigroups ($d \ge 3$).

## Contents

- `verify.py` — Standalone Python 3 verification and calibration script (`numpy`, `scipy`). Verifies the exact Beigi–Datta–Rouzé single-site constant $\alpha_2(\mathcal{L}_\sigma)$ across $d = 2, 3, 4$ (both tracial and non-tracial $\sigma$) to $\sim 10^{-16}$, calibrates multi-site evaluations on $n = 2$ qudits against Dong et al.'s $\frac{2}{3\ln 2}\alpha_2$ bound, and provides a counterexample witness checker `check_tensorization_witness(sigma, n, X)`.
- `verification_output.txt` — Exact verbatim output of running `python3 verify.py`.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI session trajectory.

## Reproduction

```bash
python3 verify.py
```
