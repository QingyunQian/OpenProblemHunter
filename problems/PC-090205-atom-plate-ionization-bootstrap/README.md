# PC-90205: Sharp Exact-Newton Insertion and Elementary Screened-IMS Bootstrap Bounds for Multi-Electron Atomic Ionization Against a Conducting Plate

This directory archives the self-contained proof, standalone verification suite, verbatim verification output, chronological investigation log, verified sources, and redacted AI session trajectory for Physics Commons problem **PC-90205** (GitHub issue `#2155`).

## Main Certified Results (Exact Correlated Fermionic Hamiltonian $H_{Z,n}$)

Working strictly on the exact correlated fermionic atomic Hamiltonian $H_{Z,n}$ (using no external spectral machinery beyond Zhislin's theorem), we break both the proposer's $Z^{-2/3}$ ionization-step exponent and $Z^{1/3}$ plate-threshold exponent (`plate/shell.md`: $E_Z(Z-q) - E_Z(Z-q+1) > q^2/(384 Z^{2/3})$, $k^3 \ge 216 Z$):

1. **Theorem 1 (Exact-Newton Partition-of-Unity Bound):** $E_Z(Z-q) - E_Z(Z-q+1) > \frac{q^2}{C_0(Z) Z^{2/3}}$ with $C_0 = 64$ for all $Z \ge 1$ ($6\times$ sharper, certifying $k^3 \ge 14.70 Z$), and tiered sharp constants $C_0 = 45$ ($Z \ge 4$), $36$ ($Z \ge 10$), $23$ ($Z \ge 100$), and $14$ ($Z \ge 10^4$, $27.4\times$ sharper, certifying $k^3 \ge 1.51 Z$). Across all $500{,}500$ pairs $1 \le k \le Z \le 1000$, certified pairs jump from $91.26\%$ ($456{,}757$) to $98.02\%$ ($490{,}605$, $+33{,}848$ newly certified pairs, including Be $k=3,4$, B $k=3..5$, C $k=3..6$, Ne $k=4..10$).
2. **Theorem 2 (Explicit $L^3$ Exterior Electron-Count Bound):** $\|N_{\mathrm{out}}(s)\|_3 \le \min(Z, A_1 Z^{2/3} L(s)/s + A_2 Z^{1/3} q^{1/2}/s^{1/2})$ with $(A_1, A_2) = (565, 16)$ ($Z \ge 1$) and $(151, 8)$ ($Z \ge 10^4$).
3. **Theorem 3 (Pass-1 Screened-Insertion Bound):** $E_Z(Z-q) - E_Z(Z-q+1) > \frac{q^{5/3}}{C_3 Z^{1/3}(2+\log(Z/q))^{5/6}}$ ($C_3 = 600$ for $Z \ge 1$, $350$ for $Z \ge 10^4$), certifying $I_k(Z) > k/32$ for $k \ge 10.5 Z^{1/5}(2+\log Z)^{1/2}$ ($Z \ge 1$) and $k \ge 7.60 Z^{1/5}(2+\log Z)^{1/2}$ ($Z \ge 10^4$).
4. **Theorem 4 (Pass-2 $L^{8/3}$ Bootstrap — Strictly Breaking $1/3$ and $1/5$):** $E_Z(Z-q) - E_Z(Z-q+1) > \frac{q^{38/23}}{C_4 Z^{22/69}(2+\log Z)^{215/483}}$ ($\frac{22}{69} \approx 0.31884 < \frac{1}{3}$; $C_4 = 6380$ for $Z \ge 1$, $4685$ for $Z \ge 10^4$), certifying $I_k(Z) > k/32$ for $k \ge 44.6 Z^{11/57}(2+\log Z)^{215/798}$ ($Z \ge 1$) and $k \ge 37.0 Z^{11/57}(2+\log Z)^{215/798}$ ($Z \ge 10^4$), where $\frac{11}{57} \approx 0.19298 < \frac{1}{5}$.
5. **Corollary 5 (Unified Completely Log-Free Universal Polynomial Bounds, ALL $Z \ge 1$):** $I_k(Z) > k/32$ whenever **$k \ge 70 Z^{1/5}$** (or $(k+1)(2k+1) \ge \frac{3 C_0(Z)}{16} Z^{2/3}$), and **$I_1(Z) > \frac{1}{12000 Z^{1/3}}$** for every integer $Z \ge 1$.

## Contents

- `proof.md` — Complete mathematical proof of Theorems 1–4, Corollary 5, and structural obstruction analysis.
- `verify_all.py` — Standalone verification script (SymPy + 50-digit outward-rounded `mpmath.iv` + exact `fractions.Fraction`).
- `verification_output.txt` — Verbatim stdout of `python3 -I verify_all.py`.
- `log.md` — Chronological investigation log.
- `sources.md` — Verified opened literature and repository references.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI solver trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## Reproducing Verification

```bash
python3 -I verify_all.py
```

Requires Python 3 with `sympy` and `mpmath`. Expected runtime: ~2.5 seconds; exit code `0`.
