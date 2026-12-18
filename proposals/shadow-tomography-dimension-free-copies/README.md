# Optimal Dimension-Free Copy Complexity of Shadow Tomography (`op_428e6c37ba03149a`)

This directory contains a Physics Commons `[New problem]` proposal and verification/consistency-checking suite for **QIQCOP `op_428e6c37ba03149a`**: determining whether general list-dependent collective shadow tomography of $M \ge 2$ known two-outcome effects $0 \preceq E_1, \dots, E_M \preceq I_d$ on an arbitrary $d$-dimensional quantum state $\rho$ to additive error $\varepsilon \in (0, 1/4)$ with probability at least $2/3$ can always be solved using $N \le \lceil C \varepsilon^{-2} \log M \rceil$ copies of $\rho$ for a universal constant $C > 0$ independent of $d$.

## Problem Summary

- **Target question:** Does there exist a universal constant $C > 0$ (independent of $d$, $M$, $\varepsilon$, and the list $E_1, \dots, E_M$) such that for every $d \ge 2$, $M \ge 2$, $0 \preceq E_1, \dots, E_M \preceq I_d$, and $\varepsilon \in (0, 1/4)$, a collective POVM on $N \le \lceil C \varepsilon^{-2} \log M \rceil$ copies of $\rho$ yields estimates $\widehat{\mu}_j$ satisfying $\max_j |\widehat{\mu}_j - \operatorname{Tr}(\rho E_j)| \le \varepsilon$ with probability at least $2/3$ for all $\rho \in \mathcal{D}(\mathbb{C}^d)$?
- **Best lower bound (`arXiv:1711.01053`, Theorem 19):** Aaronson established $N = \Omega(\min\{d^2, \log M\} / \varepsilon^2)$, matching $\Omega(\varepsilon^{-2} \log M)$ whenever $d^2 \ge \Omega(\log M)$ (while for $d^2 \le \log M$, full state tomography already achieves $O(d^2 / \varepsilon^2) \le O(\varepsilon^{-2} \log M)$).
- **High-precision & online dimension-dependent regimes:** Chen, Li, and Liu (`arXiv:2407.13874`, Theorem 2.1) achieved $O(\varepsilon^{-2} \log M)$ for $\varepsilon = O(d^{-12})$, and Pelecanos, Spilecki, and Wright (`arXiv:2510.07788`, Theorem 1.9 / Theorem 7.1) extended $O(\varepsilon^{-2} \log M)$ to $\varepsilon = O(1/d)$ via the debiased Keyl's algorithm. For general $\varepsilon$, Chen, O'Donnell, Pelecanos, and Wright (`arXiv:2607.29686v2`, Theorem 1.2) achieved $O(\varepsilon^{-3} \log M \sqrt{\log d})$ even online (improving Bădescu–O'Donnell's $\widetilde{O}(\varepsilon^{-4} \log^2 M \log d)$ in `arXiv:2011.10908v4`).
- **Best dimension-free upper bounds (Aug–Oct 2026):** Building beyond Sinha's $O(\varepsilon^{-2} \sqrt{M} \log M)$ (`arXiv:2411.01420`) and Chen–O'Donnell–Pelecanos–Wright's $O(\varepsilon^{-2} \sqrt{M})$ (`arXiv:2607.29686v2`, Theorem 1.3), Jeronimo, Huang, and Liu (`arXiv:2608.06345v3`, Theorems 1.2 and 5.8) and independently Grewal, Pelecanos, Spilecki, Tang, and Wright (`arXiv:2610.06781v1`, Theorems 1.1 and 4.2) proved a dimension-free copy complexity of
  $$N = O\!\left(\frac{\log M \log(M/\delta)}{\varepsilon^2}\right),$$
  which at constant failure probability $\delta = 1/3$ leaves the worst-case gap $\Omega(\varepsilon^{-2} \log M)$ versus $O(\varepsilon^{-2} \log^2 M)$.

## Files

- `verify.py`: Standalone Python 3 + NumPy calibration and instance-checking suite verifying:
  1. Commuting simultaneous diagonalization vs. non-commuting Pauli effects, $[-1,1] \leftrightarrow [0,1]$ observable rescaling, and simultaneous median-of-means $\delta$-boosting without an extra $\log M$ factor.
  2. Aaronson's (`arXiv:1711.01053`) exact Holevo entropy gap $1 - h_2(\tfrac{1}{2} + 3\varepsilon) = \Theta(\varepsilon^2)$ and the Pelecanos–Spilecki–Wright (`arXiv:2510.07788`) $\varepsilon = 1/d$ high-precision crossover.
  3. Completed standard PGM and Fréchet log-derivative integral PGM POVM identities (`arXiv:2608.06345v3` Def. 2.1, `arXiv:2610.06781v1` Def. 3.1 & Lem. 3.2) and the Barnum–Knill / Mishra–Lami–Wilde factor-of-2 MSE inequality.
  4. Grewal et al. (`arXiv:2610.06781v1`, Sec. 2.5) PGM Decay Conjecture obstructions: odd-$d$ circulant cycle ensemble, 5-Pauli pairwise-anticommuting ensemble, and single-qubit $n$-copy continuous-arc Dicke-basis decay.
  5. Averaged rotated-Petz recovery PGM detailed balance and conditional mean-bias bound (`arXiv:2608.06345v3`, Lem. 4.1 & Cor. 4.4), geometric precision refinement copy budget (Thm. 5.8), and finite-$(d, M, \varepsilon)$ regime comparison.
  6. Positive and negative controls for `--check-json`.
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted primary-source audit and verification trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft Physics Commons `[New problem]` title and 12-heading issue body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the self-test and calibration suite:
```bash
python3 -B verify.py
```

Check a finite-dimensional POVM list (`povm_list`) or sample-complexity grid (`bound_claim`):
```bash
python3 -B verify.py --check-json instance.json
```
