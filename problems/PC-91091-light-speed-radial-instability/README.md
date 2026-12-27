# PC-91091: Disproof of Light-Speed Sound Minimizing Radial Instability per Unit Central Redshift

**Physics Commons Submission:** https://github.com/OpenRSI-Foundation/physics-commons/issues/10295

## Overview

**Answer:** **NO.** Light-speed sound ($z = d\rho/dp \equiv 1$) does **not** minimize the asymptotic radial-pulsation Morse index per unit central logarithmic redshift. Specifically, $$\alpha := \lim_{h\to\infty}\ \inf_{\text{allowed stars with } H \ge h}\frac{N}{H} \le \frac{1}{H_{\text{sh}}} < 0.54217007 < 0.5513288954\ldots = \frac{\sqrt{3}}{\pi},$$ strictly below $\sqrt{3}/\pi$ by a certified margin exceeding $0.0091588$ (more than $1.66\%$).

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
