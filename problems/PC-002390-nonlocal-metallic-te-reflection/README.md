# PC-002390 — First-Principles Dissipative Nonlocal Metallic Permittivity for Strongly Evanescent s-Polarized Wave Reflection

**Partial negative result.** The specular Boltzmann–Chambers, diffuse Wiener–Hopf and quantum Kliewer–Fuchs predictions remain close to the local Drude baseline for the tested parameters. They do not explain either the reported 8.9–41.3% magnitude discrepancy or the Au–Au Casimir discrepancies. For the phase comparison we retain the published sign as the primary reading. Conjugation is a sensitivity test only. We withdraw any assertion that the experimenters made a phase-sign error.

[Section 5.3 of the analysis](proof.md) addresses the RC and RL calibration checks and compares two phase conventions. A new phase-independent gain test gives a minimum worst-case relative magnitude discrepancy of 12.9475% for a single frequency-independent gain over the 150 central values. The two witness rows remain incompatible under the stated interval errors. Neither the grid-based minimax comparison nor this sensitivity test identifies the underlying experimental or theoretical cause. The original trajectory describes the initial investigation and is superseded on interpretation by this revision.

## Contents

- `proof.md`: Complete derivation, Theorems 1–4 & Proposition 5, full two-regime comparison tables, conditional phase and gain tests, and 19 verified references.
- `verify_all.py`: Deterministic, self-contained 8-suite verification script embedding all 150+60 Dhital et al. points and 100 Au–Au Casimir points (zero warnings under `python3 -W error -B`, runs in ~14 s).
- `verification_output.txt`: Verbatim stdout from an independent clean replay of `verify_all.py`.
- `log.md`: Research, derivation, and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted AI solver trajectory.
- `SHA256SUMS`: Integrity checksums for all tracked artifacts.

## Reproducibility

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -B verify_all.py
```

Verify checksums:

```bash
shasum -a 256 -c SHA256SUMS
```
