# PC-91016: Exact Critical Contrast for Two-Tone Acoustic Attenuation (PC-91016)

**Physics Commons Submission:** https://github.com/OpenRSI-Foundation/physics-commons/issues/10002

## Overview

For each impedance contrast parameter $h > 0$, let $c = \sqrt{1+h}$, $s = \sqrt{h}$, and $Z_\pm = c \pm s$. Over all finite periodic acoustic cells with positive layer thicknesses $l_1, \dots, l_m > 0$ summing to $1$ and layer impedances $Z_j \in \{Z_+, Z_-\}$, let $$P_n(l, Z) = \begin{pmatrix} \cos(n\pi l) & Z\sin(n\pi l) \\ -Z^{-1}\sin(n\pi l) & \cos(n\pi l) \end{pmatrix}, \qquad D_n = \frac{1}{2}\operatorname{tr}\!\left(\prod_{j=m}^{1} P_n(l_j, Z_j)\right) \quad (n = 1, 2),$$ $W = \min(|D_1|, |D_2|)$, and $B(h) = 1 + \frac{3}{2}h$ (attained by the $(1/3, 2/3)$ bilayer). Then the first contrast admitting a strict improvement over the...

## Contents

- `certA_data.json` — Supporting verification artifact.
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
