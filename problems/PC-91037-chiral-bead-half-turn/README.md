# PC-91037: Half-Turn Symmetry Maximizes Leading Chiral Torque on Four Dilute Beads

## Overview

**Answer:** **YES.** Half-turn symmetry attains the exact leading asymptotic maximum of the orientation-averaged chiral torque on four dilute spherical beads in a collisionless molecular gas with diffuse cosine-law reflection:

$$\lim_{a \downarrow 0} \frac{M_2(a)}{M(a)} = 1.$$

More strongly, in the limiting four-dimensional disk-shadow optimization problem characterizing $M(a) = \frac{a^4}{9\pi}(K + O(a))$ and $M_2(a) = \frac{a^4}{9\pi}(K_2 + O(a))$, every global maximizer satisfies both half-turn symmetry conditions $t + u = 1$ and $|p| = |q|$, whence $K = K_2 > 0.09667$.

## Proof Structure

1. **Physical reduction (`proof.md`, Section 2):** Self-contained derivation of path reversal, uniform $O(a^6)$ multi-hit and endpoint-visibility bounds, the $-\frac{1}{9\pi}$ two-hit integral, double-shadow inclusion–exclusion, unique diameter-pair selection, uniform $O(a^5)$ planar projection estimates, and attainment of $K$ and $K_2$.
2. **Rigorous outward-rounded certification of $K = K_2$ (`proof.md`, Sections 3–8; `verify_all.py`):**
   - **Certificate 0:** Rational half-turn symmetric trial certifying $K_2 \ge K_* > 0.09667$.
   - **Certificate 1:** Closed-form capped angular upper envelopes eliminating $L \ge 8$, the middle-gap-smallest regime $u-t \le \min(t,1-u)$, and $\chi \notin [1.338, \pi - 1.338]$, localizing $(t, u)$ to $R_{tu}^+$.
   - **Certificate 2:** Exact decoupled 1D deficit subtraction localizing both transverse radii $P, Q$.
   - **Certificate 3:** Global axial symmetry rigidity ($t + u = 1$) via the exact singularity-free $\partial_\delta \mathcal{J}$ formula with signed $(r,s) \leftrightarrow (s,r)$ cancellation dominating the cusp $\min(t, 1-u) = t_0 - |\delta|$.
   - **Certificate 4:** Two-tier 4D deficit pruner on the axial slice $t + u = 1$ enclosing all remaining candidates inside symmetric squares $[P_a, P_b]^2$ per $(t, \chi)$ tile.
   - **Certificate 5:** Zero-boundary-term Reynolds transport formulas and fixed-grid exact separable trigonometric interior integration certifying strict transverse concavity $\Delta^3 \partial_\rho^2 \mathcal{J} < 0$ across every active square $[P_a, P_b]^2$, forcing $P = Q$.

## Contents

- `README.md` — Problem summary and reproduction instructions.
- `proof.md` — Complete self-contained mathematical proof.
- `verify_all.py` — Deterministic single-threaded verification script (all 6 certificates + independent cross-checks).
- `verification_output.txt` — Captured stdout of `verify_all.py`.
- `log.md` — Chronological research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted problem-solving trajectory.
- `SHA256SUMS` — SHA-256 integrity checksums for all committed files in this directory.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

Text and data are licensed under CC BY 4.0; code is licensed under Apache-2.0.
