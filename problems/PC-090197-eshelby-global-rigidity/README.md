# PC-90197: Global Rigidity, Ellipsoidal Obstacle Positivity, and Rotational Obstructions for the Double-Eigenvalue Strong Eshelby Problem

This directory archives the self-contained proof, standalone verification suite, verbatim verification output, chronological log, verified sources, and redacted AI session trajectory for Physics Commons problem **PC-90197** (GitHub issue `#2021`).

## Positioning & Main Results (Global Non-Local Regime, Disjoint from `#2398`)

Whereas partial solution `#2398` established local $C^4$ quantitative stability near aligned spheroids and generic ellipsoids (explicitly leaving open *all* global bounded connected Lipschitz inclusions without smallness), we prove four global (non-local) rigidity and obstruction theorems for arbitrary bounded connected Lipschitz domains $\Omega \subset \mathbb{R}^3$ under a single double-eigenvalue eigenstress $S = a I + d\, e e^T$ ($`|e| = 1`$, $d \ne 0$, $`t := a\mu / ((\lambda+\mu)d)`$):

1. **Theorem 1 (Global Ellipsoid-Matched Rigidity for $`t \in (-\infty, -1] \cup [\tfrac{1}{2}, +\infty)`$):** Removes all three extra restrictions of Yuan–Huang–Wang (2023) Theorem 3.3 ($`E \supset \Omega`$, same-sign eigenstress eigenvalues, and the single tuned elastic tensor at $`t = \tfrac{1}{2}`$). For every bounded connected Lipschitz $\Omega$, every admissible isotropic $`(\lambda, \mu)`$, and every $`t \in (-\infty, -1] \cup [\tfrac{1}{2}, +\infty)`$, $`\nabla u_\Omega|_\Omega = \nabla u_E|_E`$ forces $\Omega$ to be a homothetic copy of $E$. Proved via minimal enclosing homothetic ellipsoid KKT normal balancing and a globally continuous fixed-sign gradient kernel identity, whose sign range is proved sharp.
2. **Theorem 2 (Exact Global Ellipsoidal Exterior Positivity, Distributional Virial Identity, and Variational Obstacle Rigidity for ALL $`t \notin (0, 1)`$):** Derives a manifestly positive Ferrers–Dyson integral representation of $`P_E^{(e)} - Q_{P^{(e)},E} > 0`$ outside *every* triaxial, arbitrarily tilted ellipsoid $E \subset \mathbb{R}^3$, proves $`(N_E - P_E^{(e)}) - Q_{N-P^{(e)},E} > 0`$ via orthogonal decomposition, proves the boundary-integral-free distributional virial identity $`\int_\Omega W_\Omega = \frac{4}{5} c_\Omega |\Omega|`$, and establishes unconditional equal-volume energy comparison and global variational obstacle uniqueness across the entire definite-sign regime $`t \in (-\infty, 0] \cup [1, +\infty)`$ without requiring $`\nabla(\partial_3 N)`$ matching.
3. **Theorem 3 (Shifted-Axis Rotational Energy Identity, Observable Interior Field-Symmetry Rigidity, and Toroidal Obstructions):** Optimizes $`\mathcal{I}_t(L_p \chi_\Omega)`$ over all shifted vertical axes $p \in \mathbb{R}^2$, yielding a universal global moment-Hessian-center inequality with zero symmetry assumptions on $\Omega$; deduces global axisymmetry under purely observable interior field symmetry ($`H`$ commuting with axial rotations) and weakens `#2021`'s axis-intersection condition to even a single boundary point in $\overline{\Omega}$; proves $`C_0 = \frac{1+\alpha}{2} r_*^2 > 0`$ unconditionally for axisymmetric tori; constructs explicit non-ellipsoidal toroidal solutions to $`\nabla(\partial_3 N_\Omega) = \text{const}`$; and excludes thin circular-section tori explicitly at $`O(1)`$ ($`t \ne \tfrac{1}{4}`$) and $`O(1/R)`$ ($`t = \tfrac{1}{4}`$) with exact cubic residual $`W_1^{\mathrm{cub}} = -\frac{1}{192} u^3 + \frac{1}{64} u z^2`$.
4. **Theorem 4 (Complementary Analytic Proofs):** Gives an elementary 8-line Legendre-ODE Wronskian proof of $`\Delta_L(c) > 0`$ for all $`c \in (0, \infty)`$ and $L \ge 3$ (independent of `#2398`'s tridiagonal resolvent), and derives the $`t`$-independent projective physical-sphere resonance obstruction $`\Pi_{\le j-1}(\hat{p}_3^3 \Phi) = 0`$.

## Contents

- `proof.md` — Complete mathematical proofs of Theorems 1–4 and open-frontier discussion.
- `verify_all.py` — Standalone verification script (SymPy + 50-digit `mpmath` + 3D quadrature + Fourier Plancherel + negative controls).
- `verification_output.txt` — Verbatim stdout of `python3 -I verify_all.py`.
- `log.md` — Chronological investigation log.
- `sources.md` — Verified opened primary sources.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI solver trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## Reproducing Verification

```bash
python3 -I verify_all.py
```

Requires Python 3 with `sympy`, `mpmath`, `numpy`, and `scipy`. Expected runtime: ~15 seconds; exit code `0`.
