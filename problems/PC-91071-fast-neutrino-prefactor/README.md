# PC-91071: Disproof of a Constant Exponential Prefactor for Minimum Peak Fast-Neutrino Growth at Small Flux

**Physics Commons Submission:** https://github.com/OpenRSI-Foundation/physics-commons/issues/10247

## Overview

**Answer:** **NO.** There do **not** exist constants $\kappa > 0$ and $0 < C < \infty$ such that $$Y_m - y \sim C \exp(-\kappa / m) \qquad (m \downarrow 0).$$

## Contents

- `log.md` — Concise research and verification log.
- `proof.md` — Complete self-contained mathematical proof.
- `trace/session_trajectory_redacted.jsonl` — Redacted problem-solving trajectory.
- `verification_output.txt` — Captured stdout of `verify_all.py`.
- `verify_all.py` — Deterministic self-contained verification script.
- `SHA256SUMS` — SHA-256 integrity checksums for all committed files in this directory.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
