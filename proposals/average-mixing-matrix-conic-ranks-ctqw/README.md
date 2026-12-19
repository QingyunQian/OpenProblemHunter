# Extremal Nonnegative, Completely Positive, and CPSD Ranks of the Average Mixing Matrix in Continuous-Time Quantum Walks

This proposal formalizes Open Problems 4.2, 4.3, 4.4, and 4.5 of Coutinho and Guo (`arXiv:2404.02236`, April 2024, Section 4.1) on the conic matrix ranks — **nonnegative rank** ($\operatorname{rank}_+$), **completely positive rank** ($\operatorname{cp-rank}$), and **completely positive semidefinite rank** ($\operatorname{cpsd-rank}$) — of the average mixing matrix $\widehat{M}(G) = \sum_r E_r \circ E_r$ of a continuous-time quantum walk on a simple unweighted graph $G$. Building on Godsil (*JCTA* 2013), Laurent–Piovesan (*SIAM J. Optim.* 2015), Fawzi–Gouveia–Parrilo–Robinson–Thomas (*Math. Program.* 2015), and Coutinho–Godsil–Guo–Zhan (*Electron. J. Combin.* 2018), it asks for graph-theoretic characterizations of extremal conic ranks $\operatorname{rank}_+(\widehat{M}) = n$ and $\operatorname{cp-rank}(\widehat{M}) = n$, explicit determination of $\operatorname{cpsd-rank}(\widehat{M})$, and combinatorial/automorphism consequences of extremality.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact spectral and conic-factorization calibration verifying the universal $\operatorname{cpsd-rank} \le n$ PSD Gram realization $X_u = \sum_r E_r e_u e_u^T E_r$ across six graphs (plus direct CTQW time-averaging on $P_4$), explicit simple-spectrum CP factorizations on $P_3$–$P_6$ and an asymmetric non-bipartite $6$-vertex graph saturating $\operatorname{rank}(\widehat{M}) = n - 1$, exact full conic rank $\operatorname{rank}_+ = \operatorname{cp-rank} = n$ on $K_4, K_5, K_6$, and the Petersen graph ($n = 10$) full-rank Bose–Mesner benchmark (`< 0.2 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
