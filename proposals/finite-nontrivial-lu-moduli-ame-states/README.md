# Finite Nontrivial LU Moduli of AME States (`op_0c86d9293aba3b01`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_0c86d9293aba3b01`** (Open Problem **T5** of Rajchel-Mieldzioć et al., *Rep. Prog. Phys.* **89**, 057601, 2026): determining whether any pair of integers $(N, d)$ with $N, d \ge 2$ admits finitely many, yet strictly more than one, local-unitary (LU) equivalence classes of absolutely maximally entangled states $\operatorname{AME}(N, d)$.

## Problem Summary

A unit vector $|\psi\rangle \in (\mathbb{C}^d)^{\otimes N}$ is an **absolutely maximally entangled state** $\operatorname{AME}(N, d)$ if every reduced density operator on at most half the parties is maximally mixed:
$$\operatorname{Tr}_{S^c}\!\left(|\psi\rangle\langle\psi|\right) = \frac{I_{d^{|S|}}}{d^{|S|}} \qquad \forall\, S \subseteq \{1, \ldots, N\},\; |S| \le \left\lfloor \frac{N}{2} \right\rfloor.$$
Let $\mathcal{A}_{N,d}$ denote the set of normalized $\operatorname{AME}(N, d)$ states, and define local-unitary equivalence by
$$|\psi\rangle \sim_{\mathrm{LU}} |\phi\rangle \iff |\psi\rangle = (U_1 \otimes \cdots \otimes U_N)|\phi\rangle \quad \text{for some } U_1, \ldots, U_N \in U(d).$$
(By Kempf–Ness criticality of $1$-uniform states, LU, LOCC, and SLOCC equivalence coincide on $\mathcal{A}_{N,d}$; Burchardt–Raissi 2020.) Let $\mathfrak{M}_{N,d} := \mathcal{A}_{N,d} / \!\sim_{\mathrm{LU}}$ be the LU moduli space.

- **Open question:** Do there exist integers $N, d \ge 2$ such that $1 < |\mathfrak{M}_{N,d}| < \infty$?
- **Known cardinality frontier & late-2026 developments:**
  - *Complete resolution for all $N \le 5$ and all $d = 2$:* Every known nonempty $\mathfrak{M}_{N,d}$ with $N \le 5$ or $d = 2$ has cardinality $1$ or $\infty$:
    - $|\mathfrak{M}_{N,d}| = 0$: $(4, 2)$ and $(N, 2)$ for all $N \ge 7$ (Higuchi–Sudbery 2000; Rains 1999; Scott 2004; Huber–Gühne–Siewert 2017).
    - $|\mathfrak{M}_{N,d}| = 1$: $(2, d)$ for all $d \ge 2$; $(3, 2)$ (Dür–Vidal–Cirac 2000); $(4, 3)$ (Rather–Ramadas–Kodiyalam–Lakshminarayan 2023); $(6, 2)$ (Rains 1999).
    - $|\mathfrak{M}_{N,d}| = \infty$: $(3, d)$ for all $d \ge 3$ and $(5, d)$ for all $d \ge 2$ (Ramadas–Lakshminarayan 2025, Theorems 2–3; complete orbifold classification $\mathfrak{M}_{5,2} \cong \mathbb{CP}^1 / A_4$ by Tan 2026, Theorem 1.1); $(4, d)$ for all $d \ge 4$ (Rather et al. 2023); $(6, d)$ for all $d \notin \{2, 3, 6\}$ (Ramadas–Lakshminarayan 2025, Corollary 2); $(7, 6)$ and $(9, 6)$ (Pandya, `arXiv:2612.00509v1`, November 30, 2026).
  - *Smallest open cells:* Any pair realizing $1 < |\mathfrak{M}_{N,d}| < \infty$ must satisfy $N \ge 6$ and $d \ge 3$; at $N = 6$, only $d = 3$ and $d = 6$ remain unclassified (both exist), and at $N = 7$, $(7, 3), (7, 4), (7, 5)$ are the smallest unclassified cells.
  - *Isolated orbits coexist with multiplicity (Pandya, `arXiv:2612.00509v1`, November 30, 2026):* In $\operatorname{AME}(9, 6)$, Pandya proved that Kitamura's state and $210$ additional states form locally isolated $0$-dimensional LU orbits (exact linearized kernel dimension $316 = 9 \cdot 6^2 - 8$), alongside continuous curves giving $|\mathfrak{M}_{9,6}| = \infty$. This shows that isolated LU classes can occur with multiplicity $> 1$, sharpening the question of whether an entire $\mathfrak{M}_{N,d}$ can consist solely of finitely many $> 1$ isolated classes.
- **Distinction from `PC-000261` and `PC-009335`:** `PC-000261` addresses AME *existence* ($|\mathfrak{M}_{N,d}| = 0$ vs. $\ge 1$), and `PC-009335` addresses the *four-qudit* LU classification—where the cardinality $|\mathfrak{M}_{4,d}| \in \{0, 1, \infty\}$ is already completely settled for all $d$ (Rather et al. 2023), so no $N = 4$ family can ever realize $1 < |\mathfrak{M}_{N,d}| < \infty$.

## Files

- `verify.py`: Pure Python 3 standard library calibration suite (`0.7664 s` runtime) plus `--check-json` candidate verifier.
- `verification_output.txt`: Verbatim stdout from `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and verification suite:
```bash
python3 -B verify.py
```

Check one or more candidate $\operatorname{AME}(N, d)$ states in JSON format:
```bash
python3 -B verify.py --check-json candidate.json
```
