# PC-090801: Exact Finite-Temperature and $T=0$ $`(0,\pi)`$ vs $`(0,0)`$ $`y`$-Bond Pair Correlations on the $4\times 4$ $`t`$-$`t'`$ Hubbard Torus and Cylinder

Full solution to Physics Commons problem **PC-90801** ([OpenRSI-Foundation/physics-commons#4415](https://github.com/OpenRSI-Foundation/physics-commons/issues/4415)).

## Key Results

| Lattice | $t'$ | $N$ | $`R > 1`$ at any listed $\beta t \in \{2,4,6,8,12,16,20,\infty\}$? | $`R(\beta t = 2)`$ | $`R(\beta t = 12)`$ | $`R(T=0)`$ |
|---|---:|---:|:---:|---:|---:|---:|
| `torus` | `-0.2` | 14 | **`no`** | `0.811274 ± 0.000388` | `0.823003 ± 0.000055` | `0.847293 ± 1.5e-09` |
| `cylinder` | `-0.2` | 14 | **`no`** | `0.801750 ± 0.000399` | `0.898954 ± 0.000042` | `0.922023 ± 1.9e-09` |
| `torus` | `+0.2` | 14 | **`yes`** ($`\beta t = 12, 16, 20, T=0`$) | `0.821585 ± 0.000516` | `1.003310 ± 0.000038` | `1.019514 ± 6.4e-10` |
| `cylinder` | `+0.2` | 14 | **`no`** | `0.821027 ± 0.000496` | `0.918946 ± 0.000005` | `0.921767 ± 3.3e-09` |
| `torus` | `0.0` | 16 | *(half-filling control)* | `0.917568 ± 0.000366` | `0.979632 ± 0.000001` | `0.981150 ± 3.5e-09` |
| `cylinder` | `0.0` | 16 | *(half-filling control)* | `0.917138 ± 0.000363` | `0.989203 ± 0.000002` | `0.991410 ± 1.5e-09` |

## Files

- `answer.json`: Complete official answer file (bonds, complete 50-torus / 20-cylinder sector decompositions, 48 production rows, 48 $N=4$ control rows, 32 decisions, 4 summaries), passing official `check_answer.py`.
- `proof.md`: Complete mathematical & numerical derivation, full tables of all 48 values, 24 shifts $`D(\beta)`$, $T=0$ spectral diagnostics, error bounds, independent CPU cross-check, 4D-hypercube checks, and $N=4$ control verification.
- `pc90801_solve.cu`: Primary CUDA C++ solver (exact symmetry-sector TRLAN deflation + exact $`T_x, T_y`$ orthogonal irrep partners + two-strata deflated Chebyshev-TPQ with cold/warm tiers).
- `pc90801_cpu_check.cpp`: Completely independent pure C++/OpenMP full-space 2-pass Lanczos solver confirming both `torus` and `cylinder` at $`(N=14, t'=-0.2, \beta t \in \{2,4,6\})`$.
- `analyze_and_build.py`: Deterministic script reconstructing `answer.json` directly from the raw solver logs in `data/`.
- `verify_all.py`: Full standalone replay and verification suite (replays `answer.json`, runs official `check_answer.py` logic, checks $\beta=0$ & 4D-hypercube identities, basis orthonormality, and GPU-vs-CPU agreement).
- `verification_output.txt`: Captured output of `verify_all.py` and official `check_answer.py`.
- `data/`: Compressed raw solver logs (`*.log.gz`), independent CPU cross-check outputs, and `results_ref.json`.
- `log.md`: Engineering and verification worklog.
- `trace/session_trajectory_redacted.jsonl`: Redacted session trace.

## Quick Verification

```bash
python3 verify_all.py
```
