# PC-91032: Complete Resolution of PC-91032: A Waterbag Minimizes the Spherical Dark Matter Annihilation Signal in Every Aperture

**Physics Commons Submission:** https://github.com/OpenRSI-Foundation/physics-commons/issues/10049

## Overview

**Verdict: YES.** For every admissible spherical self-consistent equilibrium halo and every circular aperture radius $0 < b < 1$, $$ J_b(\rho) \ge J_b(\rho_*), $$ with equality if and only if $\rho = \rho_*$ almost everywhere on $[0, 1]$.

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
