# PC-91013: Nonexistence of Exact Half-Frequency Bound Modes in a Two-Tone Time-Modulated Dielectric Slab (PC-91013)

**Physics Commons Submission:** https://github.com/OpenRSI-Foundation/physics-commons/issues/9948

## Overview

**Theorem 1 (Negative Resolution of PC-91013).** Let $$e(t) = a + b\cos t + c\cos(2t + \phi), \qquad a, \phi \in \mathbb{R}, \quad b, c > 0, \quad \min_{t \in \mathbb{R}} e(t) > 0,$$ inside $|x| < L$ ($L > 0$), with $e \equiv 1$ in $|x| > L$, and let $3/2 < k < 5/2$. Consider the two source-free Maxwell scalar systems with tangential factor $\exp(iky)$:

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
