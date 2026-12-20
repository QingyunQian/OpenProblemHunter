# Finite efficiency kd²/n of weight-six, degree-six CSS codes through 144, 288 and 512 qubits

### Field

Quantum Information & Computation — Quantum Error Correction & Quantum LDPC Codes

### Statement

A binary Calderbank–Shor–Steane (CSS) quantum error-correcting code $\mathcal{C} = [[n, k, d]]_2$ is specified by binary parity-check matrices $H_X \in \mathbb{F}_2^{m_X \times n}$ and $H_Z \in \mathbb{F}_2^{m_Z \times n}$ satisfying $H_X H_Z^T = 0 \pmod 2$, with logical dimension $k = n - \operatorname{rank}_{\mathbb{F}_2}(H_X) - \operatorname{rank}_{\mathbb{F}_2}(H_Z) \ge 1$ and exact minimum distance
$$d = \min(d_X, d_Z), \qquad d_X = \min_{v \in \ker(H_Z) \setminus \operatorname{row}(H_X)} \operatorname{wt}(v), \qquad d_Z = \min_{w \in \ker(H_X) \setminus \operatorname{row}(H_Z)} \operatorname{wt}(w).$$
Say that $\mathcal{C}$ is a **weight-6, degree-6 CSS quantum LDPC code** — matching the hardware-level check sparsity and qubit connectivity of bivariate bicycle codes (Bravyi et al., *Nature* **627**, 778, 2024) — if:
1. *(Check weight $\le 6$)* Every row of $H_X$ and every row of $H_Z$ has Hamming weight at most $6$.
2. *(Total qubit degree $\le 6$)* Every physical qubit $q \in \{0, \dots, n-1\}$ participates in at most $6$ parity checks in total across $H_X$ and $H_Z$ combined: $\deg_X(q) + \deg_Z(q) \le 6$.

Motivated by the Bravyi–Poulin–Terhal (BPT) 2D locality invariant $k d^2 / n = O(1)$ (*Phys. Rev. Lett.* **104**, 050503, 2010), define the **finite-length weight-6, degree-6 qLDPC efficiency function**
$$E_{6,6}(N) := \max \left\{ \frac{k d^2}{n} : \exists\text{ weight-6, degree-6 CSS code } [[n, k, d]]_2 \text{ with } 1 \le n \le N \right\}.$$


Determine $E_{6,6}(N)$ separately for $N=144,288,512$. A construction must strictly improve the respective benchmark $64/5,50/3,32$ for partial credit. A converse must cover all lengths through the chosen cap and improve the corresponding locality ceiling $21689/36,74529/32,461563/64$ (and account for any stronger certified bound available there).

### Best known result

**Constructions.** The first two baselines use reported $[[120,24,8]]$ and $[[228,38,10]]$ codes. For 512 the QEC Challenge entry dated 2026-12-02 reports the pair-partition CPM code $[[512,64,16]]$, check weight and total degree 6, with exact X and Z distances 16. This gives 32, superseding 28. The external solver verdict is attributed to that entry. This calibration recomputes the efficiency, without rerunning its full distance search.

**Locality.** At distance at least two each nonfrozen coordinate needs both an X and a Z check, since otherwise a single-site Pauli would commute and be logical unless it is itself stabilized. A frozen site is locally preparable. The two checks overlap evenly, hence their union has size at most $6+6-2=10$. Use Corollary 34 and Theorem 35 of arXiv:2311.08653 with locality 10. Set $a=\lfloor(n-d+1)/10\rfloor$, $b=n-2(d-1)-a$. The ceiling on $k$ is $b-\lfloor b/10\rfloor$. The script maximizes the resulting integer relaxation over all lengths and distances (distance one separately), obtaining the three ceilings above.

**Check-weight LP.** A further test is the CSS weight enumerator relaxation of arXiv:2601.15446, Theorems IV.3–IV.5, optimizing over the two constituent dimensions. In particular for either check span of rank $r$ with check-span distribution $A$, independent generator products imply $\sum_{i=0}^{6m} A_i\ge\sum_{j=0}^m\binom{r}{j}$ for $0\le m\le\lfloor n/6\rfloor$. These necessary constraints supplement duality, nesting and distance. They do not enforce total degree. No numerical optimum of this LP is asserted here.

**Packing comparison.** The pure-code Hamming relaxation uses both $2t+1$ and $2t+2$ at packing radius $t$. Its maxima are $3610/9,17797/12,575505/128$. Ratios to the constructive benchmarks are about 31.34, 88.99 and 140.50 respectively. Purity is not assumed in the problem.

### Why it matters

This separates the finite cost of sparse syndrome checks from the stronger geometric restrictions of planar codes.

### How an answer can be checked

For each exact value give a matching construction and universal converse, including degenerate CSS codes. A construction needs both matrices, binary ranks and certified distance. A logical witness alone only bounds distance from above. Use `python3 verify.py --check-json candidate.json` for structure and witness checks (n, HX and HZ row supports indexed from zero, d and logical with type and support). Supply an independent checkable exclusion of lighter logicals of both types. For LP claims specify the relaxation and exact dual or infeasibility certificates.

From the pinned Materials directory run `python3 verify.py` with Python 3.12 and NumPy. See `verification_output.txt` for the recorded checks.

### Sources

- S. Bravyi, A. W. Cross, J. M. Gambetta, D. Maslov, P. Rall, and T. J. Yoder, *High-threshold and low-overhead fault-tolerant quantum memory*, Nature **627**, 778–782 (2024), https://doi.org/10.1038/s41586-024-07107-7, https://arxiv.org/abs/2308.07915 (Table 3).
- G. Lee, *Bicycle Race: small two-block codes on the Pareto frontier* (October 2026), https://arxiv.org/abs/2610.13880.
- Z. Liang, K. Liu, H. Song, and Y.-A. Chen, *Generalized toric codes on twisted tori for quantum error correction*, PRX Quantum **6**, 020357 (2025), https://doi.org/10.1103/rmy6-9n89, https://arxiv.org/abs/2503.03827.
- M. Wang and F. Mueller, *Coprime Bivariate Bicycle Codes and Their Layouts on Cold Atoms*, Quantum **10**, 2009 (2026), https://doi.org/10.22331/q-2026-02-23-2009, https://arxiv.org/abs/2408.10001.
- L. Voss, S. J. Xian, T. Haug, and K. Bharti, *Multivariate bicycle codes*, Phys. Rev. A **111**, L060401 (2025), https://doi.org/10.1103/ll5p-z88p.
- H.-K. Lin and L. P. Pryadko, *Quantum two-block group algebra codes* (2023), https://arxiv.org/abs/2306.16400.
- S. Bravyi, D. Poulin, and B. Terhal, *Tradeoffs for reliable quantum information storage in 2D systems*, Phys. Rev. Lett. **104**, 050503 (2010), https://doi.org/10.1103/PhysRevLett.104.050503, https://arxiv.org/abs/0909.5200.
- P. Panteleev and G. Kalachev, *Asymptotically Good Quantum and Locally Testable Classical LDPC Codes* (2022), https://arxiv.org/abs/2111.03654.
- A. Leverrier and G. Zémor, *Quantum Tanner codes* (2022), https://arxiv.org/abs/2202.13641.
- Unitary Foundation qLDPC Challenge public code repository (`[[434, 62, 13]]` exact-distance entry), https://github.com/unitaryfoundation/qldpc-challenge.
- Live exact-distance benchmark record: QArena `qldpcopen` board (`n144`: $64/5$; `n288`: $50/3$; `n512`: $28$, accessed December 19, 2026), https://qarena.ai/b/qldpcopen.
- [QEC Challenge 512-64-16 entry](https://qecchallenge.com/codes/512-64-16.html).
- [arXiv:2311.08653](https://arxiv.org/abs/2311.08653), Corollary 34 and Theorem 35.
- [arXiv:2601.15446](https://arxiv.org/abs/2601.15446), Theorems IV.3–IV.5.
- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3719#issuecomment-7888037505).

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/dcf4bad8f1a870f60fb0210c907cdaa600327dc1/proposals/maximum-efficiency-weight-6-degree-6-finite-qldpc-codes/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
