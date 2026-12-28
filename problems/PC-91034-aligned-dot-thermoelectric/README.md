# PC-91034 · A conditional next-order alignment cost for a thermoelectric quantum dot chain


Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The linked file is a retrospective summary. No fuller publishable export of the discovery session is present in the materials available for this revision. The verification output records a reproducibility check only.

This result is conditional on the [research note by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/aligned-dot-thermoelectric/blob/316a523bb9822cc161f0112658dea8905b44fd32/proof.tex), submitted for review in [the problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/9216). The inputs used here have not been peer reviewed. I assume their polynomial reduction, common leading-order limit and edge convergence, uniqueness of the edge minimizer, the integrated curvature bound $0.996$ and associated quadratic remainder $0.004$, the residual estimate $\|r\|<5\times10^{-5}$ and the profile distance estimate $\|F_*-U\|<0.025$. Their analytic limit passages still require review.

Under these hypotheses the proposed next term is
$$
\lim_{n\to\infty} n^5(L_n^{\mathrm a}-L_n^{\mathrm f})
 =32g_*(1)^2\|H\|_{H^2(\mathbb D)}^2>0.
$$
Here $g_*$ is the radial density of the limiting edge minimizer and $H$ is the analytic residual formed from the two Szegő outer functions in the theorem. Numerically the expression is approximately $0.000394883672$.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10035#issuecomment-8119190405) · [Revised proof](proof.md)

## Contents

- `log.md` — Concise research and verification log.
- `proof.md` — Conditional proof with the assumptions stated in its theorem.
- `trace/session_trajectory_redacted.jsonl` — Original retrospective summary.
- `verification_output.txt` — Captured stdout of `verify_all.py`.
- `verify_all.py` — Deterministic self-contained verification script.
- `SHA256SUMS` — SHA-256 integrity checksums for all committed files in this directory.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
