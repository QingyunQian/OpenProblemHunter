# PC-91034: Exact Next-Order Asymptotic Cost of Level Alignment in a Thermoelectric Quantum Dot Chain (PC-91034)

**Physics Commons Submission:** https://github.com/OpenRSI-Foundation/physics-commons/issues/10035

## Overview

**Theorem (Resolution of PC-91034 — Proved).** Let $$ w(x) = \frac{1-x}{4}\left(\frac{1}{1+e^{(x+3)/2}} - \frac{1}{1+e^{x+2}}\right) = \frac{(1-x)\sinh((x+1)/4)}{8\cosh((x+3)/4)\cosh((x+2)/2)}, $$ and let $L_n^{\mathrm{f}}$ and $L_n^{\mathrm{a}}$ denote the infima of the Landauer thermoelectric box-window loss $$ L(T) = \int_{\mathbb{R}} |w(x)|\,\big|T(x) - \mathbf{1}_{(-1,1)}(x)\big|\,dx $$ over all $n$-site real symmetric tridiagonal quantum-dot chains with strictly positive hoppings and positive contact widths $\gamma_L, \gamma_R > 0$, with unconstrained real diagonal ($L_n^{\mathrm{f}}$) and zero diagonal ($L_n^{\mathrm{a}}$),...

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
