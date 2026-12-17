# PC-324 PXP Return Bounds — Revised v2

100% pure fixed-point integer (`int64_t` / `__int128`) + exact rational (`fractions.Fraction`) computer-assisted proof package for Physics Commons **PC-324** (bare unit-amplitude PXP ring $H = \sum_j P_{j-1} X_j P_{j+1}$, $\hbar = 1$, return probability $F_I(t) = |\langle I | e^{-itH} | I \rangle|^2$).

## Quick Verification (~5 seconds)

```bash
python3 verify_all.py
```

The Python replay checks the rate inequalities and selected witnesses from the saved data. Full regeneration uses the C++ programs with macOS Accelerate. Theorem 3 proves lower bounds for non-Néel exponents. The reference 0.01401 is only a fixed threshold, and the ordering of physical rates remains open.

To recompile and regenerate all integer certificates from scratch:

```bash
./run_all.sh
```

## Main Files

| File | Role |
| :--- | :--- |
| `proof.md` | Complete self-contained mathematical proof (Theorems 1, 2, 3; Lemmas 1.1–3.1; error budgets) |
| `log.md` | Chronological research and engineering work log |
| `trace/session_trajectory_redacted.jsonl` | Redacted timestamped AI session trajectory |
| `verify_all.py` | Master 100% exact integer & `fractions.Fraction` audit suite |
| `verification_output.txt` | Complete recorded output of `python3 verify_all.py` |
| `short_time_cert.py` | Exact integer sparse algebra + exact rational proof of Theorem 1A ($t \in (0, 0.40]$, all legal $I$) |
| `cert_universal.cpp` / `verify_universal.py` | Adaptive branch-and-bound integer certifier & exact auditor for Theorem 1B ($t \in [0.40, 5.10]$, all legal $I$) |
| `cert_periodic_k8.cpp` | Tier 1 exact integer certifier for all 34 dihedral / 36 cyclic primitive orbits of $p \le 10$ ($k=8, r_{\text{calc}}=11$) |
| `cert_highk_neel.cpp` | Tier 2A high-$k$ Néel breakthrough certifier ($k=15, r_{\text{calc}}=10, N=35, \dim=9.23\text{M}$) |
| `cert_highk_mopt.cpp` | Tier 2B capped Fuchs–Caves positive-operator 3-step `__int128` certifier for non-Néel rate bounds |
| `verify_periodic.py` | Exact rational §4 auditor + exact integer Gershgorin verifier for Theorems 2 & 3 |
| `run_all.sh` | Single-command full rebuild, certification, and verification script |
| `data/` | Raw certified integer tables and binary witness matrices |

## Author & Acknowledgments

- **Author:** Qingyun Qian (`QingyunQian`, The Hong Kong University of Science and Technology (Guangzhou), `https://github.com/QingyunQian`)
- Builds on Physics Commons `#1187` (this author), `#1193` (Xinglang Zhang & Zhiqing Cui), `#117`, and `#1102`.
