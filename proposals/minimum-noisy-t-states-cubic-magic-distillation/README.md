# Minimum Noisy $T$ States Required for Cubic Magic-State Distillation (`cubict`)

This directory contains a Physics Commons `[New problem]` proposal and exact algebraic calibration/verification suite for determining $n_{\min}(T, 3)$: the smallest number of independent noisy $T$ states $\rho_p = (1-p)|T\rangle\langle T| + p Z|T\rangle\langle T|Z$ needed by any stabilizer protocol (adaptive, postselected, or multistage) to distill a single $|T\rangle$ state with cubic error suppression $\epsilon_{\mathrm{out}} = O(p^3)$.

## Problem Summary

Bravyi and Kitaev (*Phys. Rev. A* **71**, 022316, 2005) introduced the landmark $15$-to-$1$ magic-state distillation factory achieving cubic error suppression $\epsilon_{\mathrm{out}} = 35p^3 + O(p^4)$ using the $[[15, 1, 3]]$ punctured quantum Reed–Muller code. In October 2026, Balada Gaggioli and Mareček (`arXiv:2610.31115`, Theorem 1) proved that for input-fault tolerance, **any** adaptive, postselected, or multistage stabilizer distillation protocol is matched by projecting onto a single $[[n, 1]]$ stabilizer code and postselecting on $+1$ syndromes. They completely settled quadratic ($O(p^2)$) suppression at the exact minimum $n_{\min}(T, 2) = 9$ via a non-CSS nine-input factory (error $\frac{27}{2}p^2$, improving on $10$) and an exhaustive exclusion of $n \le 8$, which via their Lemma 13 proves $n_{\min}(T, 3) \ge 10$.

- **Open question:** Determine $n_{\min}(T, 3) \in \{10, 11, 12, 13, 14, 15\}$—in particular, does any stabilizer protocol (equivalently, any $[[n, 1]]$ signed stabilizer code) with $n \le 14$ noisy $T$-state inputs achieve cubic error suppression $O(p^3)$, or is Bravyi and Kitaev's $15$-to-$1$ factory provably optimal?
- **Best known result:** $10 \le n_{\min}(T, 3) \le 15$ (`arXiv:2610.31115`, Table 1 & Discussion). Within structured classes (distance-$3$ stabilizer codes with transversal non-Clifford gates, triorthogonal codes, and SAT-searched $Z$-diagonal Pauli rotation circuits), $15$ is minimal (`arXiv:2210.14066`, `arXiv:2107.09684`, `arXiv:2606.07734`), yet the optimal $9$-input quadratic factory lies outside all of those structured classes. On the live QArena benchmark (`https://qarena.ai/b/cubict/`, instance `t-cubic-p1000`, checked December 19, 2026), $15$ remains unbeaten.

## Files

- `verify.py`: Pure Python 3 standard-library exact $\mathbb{Z}[\sqrt{2}]$ Gray-code Pauli-sum verifier plus independent exact $\mathbb{Z}[\zeta_8]$ state-vector fault-pattern cross-check and `--check-json` candidate checker.
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic exact verification suite:
```bash
python3 -B verify.py
```

Verify a candidate stabilizer factory JSON file:
```bash
python3 -B verify.py --check-json candidate.json --order 3
```
