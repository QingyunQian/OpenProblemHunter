# PC-90397: Global Optimality and Uniqueness of the Single-Turn Crack History

Complete solution package for Physics Commons problem **PC-90397** (`OpenRSI-Foundation/physics-commons#3419`):
*"Does one turn maximize crack-tip shielding by the old path in an annulus with screw mismatch?"*

## Main Theorem

For every admissible real Lipschitz crack history $p : [0, 3] \to \mathbb{R}$ ($p = 0$ on $[0, 1]$, $p(3) = 0$, $|p'| \le 1$ a.e.),
$$B(p) = \frac{\pi}{2}\, D(p) \;\le\; \frac{\pi}{2}\, D(P) = B(P),$$
with equality **if and only if** $p = P$ or $p = -P$, where $P(x) = \min(x - 1, 3 - x)$ on $[1, 3]$ (zero on $[0, 1]$). The certified optimal values are:
$$D(P) \in [0.090809251280046,\; 0.090809334506743], \qquad B(P) \in [0.14264283834969,\; 0.14264296908188].$$

## Proof Architecture (Zero Gaps Across $(0, 1]$)

By reflection symmetry $p \leftrightarrow -p$, assume $p(2) \ge 0$ and set midpoint deficit $d := 1 - p(2) \in [0, 1]$. For $d = 0$, $p \equiv P$ identically. For $d \in (0, 1]$, four certified stages close the entire continuum with strict margins:

| Regime | Exact Range of $d$ | Method | Certified Worst Margin |
|---|---|---|---|
| **Stage 0** | $P$ (tent) | Pure-`mpmath.iv` self-certified 44-pt GL + Krawczyk Brouwer certification of Schwarz–Christoffel map | Width $8.32 \times 10^{-8}$ on $D(P)$ |
| **Part B2** | $(0,\; \frac{1}{512}]$ | Outward-doubling dyadic shells ($c_w = 0.25$) + SC lower bumps + conformal/polar upper cutoffs | Apex $124.3\times$; Dyadic $\ge 4.69\times$ (L) / $\ge 2.62\times$ (R) $\to \infty$; Outer $\ge 1.59\times$ (L) / $\ge 1.28\times$ (R) |
| **Part B1** | $(\frac{1}{512},\; \frac{1}{64}]$ | Fixed outer PWL lower bumps + glued conformal upper strips + apex/mid-zone polar & conformal reserve | Apex+Mid $1.67\times$; Left $\ge 1.04\times$; Right $1.31\times$ |
| **Part A (Slice 2)** | $[\frac{1}{64},\; \frac{3}{64}]$ | Exact-`Fraction` 18-leaf sandwich-domain BnB (`128x128`), exact continuous polynomial/Parseval energy + 25-digit `mpmath.iv` cross-check | $+4.44 \times 10^{-5}$ below $D(P)$ |
| **Part A (Slice 1)** | $[\frac{3}{64},\; 1]$ | Exact-`Fraction` 220-leaf sandwich-domain BnB (`64x64`), exact continuous polynomial/Parseval energy + 25-digit `mpmath.iv` cross-check | $+1.10 \times 10^{-4}$ below $D(P)$ |

## Package Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof of Theorem 1.
- [`verify_all.py`](verify_all.py): Standalone, offline deterministic verification suite running all four stages and negative controls (`~45 s`).
- [`data/partA_tree.json`](data/partA_tree.json): Exact dyadic rational 238-leaf branch-and-bound certificate tree (`19.8 KB`).
- [`verification_output.txt`](verification_output.txt): Captured verification log from `verify_all.py`.
- [`log.md`](log.md): Chronological research and verification log.
- [`sources.md`](sources.md): Verified list of opened references.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted research trajectory.

## Quick Reproduction

```bash
python3 -B -u verify_all.py
```
Requires Python 3 with `mpmath`, `numpy`, and `scipy` (`scipy` is used solely as an untrusted candidate solver in Stage 3; every trial function is certified independently by exact closed-form continuous energy upper bounds and `mpmath.iv`).
