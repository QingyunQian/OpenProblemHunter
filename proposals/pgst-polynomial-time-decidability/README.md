# Polynomial-Time Decidability of Pretty Good State Transfer on Unweighted Graphs

This proposal formalizes Open Problem 2.4 of Coutinho and Guo (`arXiv:2404.02236`, April 2024) asking whether pretty good state transfer (PGST) between two vertices of an $n$-vertex simple unweighted graph is decidable in polynomial time (contrasting with the polynomial-time PST algorithm of Coutinho–Godsil 2017 and the splitting-field exponential-time PGST algorithm of Coutinho–Baptista–Godsil–Spier–Werner `arXiv:2208.08971`), together with the constructive problem of computing explicit transfer times $t(\varepsilon)$ achieving $|(\exp(i t(\varepsilon) A))_{ab}| \ge 1 - \varepsilon$, anchored in Godsil (*Discrete Math.* 2012), Godsil–Kirkland–Severini–Smith (*PRL* 2012), Coutinho–Godsil (*QIC* 2017), Banchi–Coutinho–Godsil–Severini (*JMP* 2017), Kempton–Lippner–Yau (*QIP* 2017), van Bommel (`arXiv:2010.06779`), Coutinho et al. (`arXiv:2208.08971`), and Coutinho–Guo (`arXiv:2404.02236`).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact spectral decomposition and continuous-time quantum walk calibration verifying PST on $P_2, P_3$, explicit PGST transfer times on $P_4, P_5, P_6$, the exact cyclotomic Kronecker parity obstruction and certified $\sup_t |U(t)_{0,7}| \le 0.958038 < 1$ bound on $P_8$, and a non-bipartite $6$-vertex all-irrational strongly cospectral test graph (`< 0.1 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
