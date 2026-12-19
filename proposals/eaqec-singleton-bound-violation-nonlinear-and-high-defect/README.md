# Maximum Violation of the Entanglement-Assisted Quantum Singleton Bound Beyond Linear Stabilizer Codes and in Multi-Qudit High-Defect Regimes

This proposal formalizes the finite-alphabet coding-theory open problem of characterizing the exact validity boundary and maximum violation $\Delta = 2(d - 1) - (n - k + c)$ of the Brun–Devetak–Hsieh (BDH) entanglement-assisted quantum Singleton bound for entanglement-assisted quantum error-correcting codes (EAQECCs) $((n, q^k, d; c))_q$ in the two sharp regimes left open after Grassl–Huber–Winter (*IEEE Trans. Inf. Theory* **68**, 2022) and Baek–Won–Kim (`arXiv:2611.32126`, 2026): (1) additive non-$\mathbb{F}_q$-linear codes over composite alphabets (where the linear threshold $k > \sigma \implies \Delta \le 0$ fails, as witnessed by $((10, 121^3, 7; 4))_{121}$) and general non-additive EAQECCs at fixed alphabet $q$; and (2) exact attainment of the Singleton-defect hull upper bound $\Delta \le B_q(k, \sigma) - 2\sigma$ for $\mathbb{F}_q$-linear stabilizer codes in the multi-qudit high-defect regime $2 \le k < \sigma$, as well as binary ($q = 2$) attainment of $\Delta = 1$ when $k = \sigma \ge 2$ ($2k > q$).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact finite-field symplectic calibration verifying: (1) Baek–Won–Kim polynomial-line EAQECCs `[[6, 1, 5; 2]]_2` ($\Delta = 1$), `[[8, 1, 7; 3]]_3` ($\Delta = 2$), and `[[12, 2, 9; 4]]_5` ($\Delta = 2$) by exhaustive coset distance checks; (2) the binary degenerate `[[9, 1, 6; 1]]_2` code ($k = 1 < \sigma = 3$, $\Delta = 1$) across all 384 vectors of $\mathcal{C}^{\perp_s} \setminus \operatorname{Hull}(\mathcal{C})$; (3) the composite-alphabet non-$\mathbb{F}_{121}$-linear additive counterexample $((10, 121^3, 7; 4))_{121}$ via an explicit Euclidean-LCD `[10, 4, 7]_{11}` GRS code (`rank(G G^T) = 4`, exact $d = 7$ over all 1464 projective lines) tensored with `[[10, 2, 7; 2]]_{11}`, certifying $k = 3 > \sigma = 1$ with $\Delta = +1$; and (4) strict compliance with the Grassl–Huber–Winter entropic Singleton region, with $((10, 121^3, 7; 4))_{121}$ saturating the MDS–EAQ boundary line (`< 0.5 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
