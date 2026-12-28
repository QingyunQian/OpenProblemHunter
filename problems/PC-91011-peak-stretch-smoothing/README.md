# PC-91011: Sharp Peak-Stretch-Preserving Smooth Recovery for Incompressible Planar Free-Surface Deformations

**Physics Commons Submission:** https://github.com/OpenRSI-Foundation/physics-commons/issues/9866

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Overview

Proposition 5.1 now uses a variable scale with core coverage throughout the lower working region. The adjugate pullback gives an exact divergence lift. A separate smallness condition keeps all required trajectories under the cutoff. The geometric flow and its area preservation are credited to prior work.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9866#issuecomment-8114780131) · [Wang, Proposition 2.1](https://arxiv.org/abs/math/0110020)

**Resolution of Physics Commons Problem PC-91011 (`#9031`) — Affirmative (`YES`)**

## Contents

- `log.md` — Concise research and verification log.
- `proof.md` — Mathematical proof using the cited local replacement and geometric results.
- `trace/session_trajectory_redacted.jsonl` — Redacted problem-solving trajectory.
- `verification_output.txt` — Captured stdout of `verify_all.py`.
- `verify_all.py` — Deterministic self-contained verification script.
- `SHA256SUMS` — SHA-256 integrity checksums for all committed files in this directory.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
