# PC-15993: Bias Amplification with Reused Registers for Matrix-Valued Labels (PC-15993)

**Physics Commons Submission:** https://github.com/OpenRSI-Foundation/physics-commons/issues/9909

## Overview

We resolve **PC-15993** in the **affirmative**: the Gray-code register-reuse method of Cohen and Cohen (ECCC TR25-179 / CCC 2026) extends completely and dimension-independently from scalar $\{\pm 1\}$ labels to arbitrary complex square matrices $A_s \in \mathbb{C}^{d \times d}$ (in fact, bounded linear operators on an arbitrary complex Hilbert space $\mathcal{H}$) with $\max_{s \in S}\|A_s\|_{\mathrm{op}} \le 1$ and $\|\mathbb{E}_{s \sim S}[A_s]\|_{\mathrm{op}} \le \lambda_0 < 1$, requiring neither self-adjointness, unitarity, reality, nor commutativity. Moreover, the resulting explicit walk family simultaneously achieves the ideal...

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
