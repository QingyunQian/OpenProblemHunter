# PC-90136: Rigorous Two-Sided Quantitative Bounds for Boundary Quasiconvexity of a Compressed Incompressible Neo-Hookean Half-Plane

This directory archives the self-contained proof, independent verification script, verbatim verification output, chronological log, verified sources, and redacted AI session trajectory for Physics Commons problem **PC-90136** (GitHub issue `#1698`).

## Main Certified Result

Let $`\lambda_c \in (0, 1]`$ be the sharp critical horizontal stretch for loss of boundary quasiconvexity of a compressed incompressible 2D neo-Hookean half-plane among smooth, compactly supported, globally injective, area-preserving deformations, and let $`\lambda_{\mathrm{ov}} \ge \lambda_c`$ be the corresponding supremum dropping global injectivity. We prove and unconditionally certify the two-sided quantitative enclosure:

$$
0.6465 = \frac{1293}{2000} < \lambda_c \le \lambda_{\mathrm{ov}} \le 0.999139 < 1.
$$

- **Part A (Certified Lower Bound $`\lambda_c > 0.6465`$):** Constructs an explicit rational multi-harmonic mixed-coordinate crease (`cand_T6.5`, cosine modes $k=0,\dots,6$, degree $N=10$, $\kappa = 999/500$, $`T = 13/2`$) decoupled from the target stretch via exact $`SL(2,\mathbb{R})`$ rescaling, proves global injectivity and $C^\infty$ area-preserving regularization, and certifies strictly negative excess energy $`E_{\mathrm{tot}}(1293/2000) \in [-0.06243003, -0.02881297] < 0`$ in outward-rounded interval arithmetic (`mpmath.iv`). This improves the previous rigorous lower bound ($`\approx 0.543689`$) by $+0.1028$ and rigorously exceeds Lonati & Riccobelli's (`arXiv:2612.24194v1`) uncertified numerical transition ($`0.640`$–$`0.641`$) by $+0.0065$.
- **Part B (First Explicit Quantitative Upper Bound $`\lambda_c \le \lambda_{\mathrm{ov}} \le 0.999139 < 1`$):** Proves the first explicit quantitative upper bound strictly below $1$ via an elementary, self-contained 2D complex-analysis argument (Wirtinger identities, Beurling–Ahlfors $`L^2`$-isometry, Bergman projection, an explicit holomorphic Disk Lemma, horizontal Plancherel yielding the Catalan generating function, and Fubini's theorem), certified at 50-digit `mpmath.iv` precision using double-Pythagorean rationals $`\gamma = 24/25, r = 5/8, \varepsilon_0 = 37/500`$.

## Contents

- `proof.md` — Complete mathematical proof of Theorem 1 (Parts A and B).
- `verify_all.py` — Standalone verification script (SymPy symbolic identities + exact $`C^3`$/Cartesian checks + outward-rounded `mpmath.iv` certifications `[CERT 1]`–`[CERT 4]`).
- `verification_output.txt` — Verbatim stdout of `python3 -I verify_all.py`.
- `log.md` — Chronological investigation log.
- `sources.md` — Verified opened literature and repository references.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI solver trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## Reproducing Verification

```bash
python3 -I verify_all.py
```

Requires Python 3 with `sympy` and `mpmath`. Expected runtime: ~3–4 minutes on a multi-core CPU; exit code `0`.
