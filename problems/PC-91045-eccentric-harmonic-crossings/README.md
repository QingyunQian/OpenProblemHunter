# PC-91045: Complete Proof of the Joint Neighboring-Harmonic Crossing Law for Eccentric Binary Gravitational Waves (PC-91045)

**Physics Commons Submission:** https://github.com/OpenRSI-Foundation/physics-commons/issues/10161

## Overview

**Theorem (Resolution: YES).** For every integer $n \ge 1$ and eccentricity $e \in (0, 1)$, let $J_k = J_k(ne)$ be the ordinary Bessel function of the first kind and let the Peters–Mathews harmonic power be $$ A_n(e) = J_{n-2} - 2e J_{n-1} + \frac{2}{n} J_n + 2e J_{n+1} - J_{n+2}, \qquad B_n(e) = J_{n-2} - 2 J_n + J_{n+2}, $$ $$ g_n(e) = \frac{n^4}{32}\left[A_n(e)^2 + (1 - e^2) B_n(e)^2 + \frac{4}{3n^2} J_n(ne)^2\right], \qquad F_n(e) = g_{n+1}(e) - g_n(e). $$ For each $n \ge 2$, let $e_n$ be the smallest zero of $F_n$ in $(0, 1)$, and set $a_n = \big(n + \frac{1}{2}\big)(1 - e_n)^{3/2}$. Then both assertions of the joint crossing law...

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
