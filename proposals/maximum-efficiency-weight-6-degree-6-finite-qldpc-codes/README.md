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


Determine $E_{6,6}(N)$ separately at $N=144,288,512$. For partial credit a construction must strictly exceed $64/5,144/7,32$ respectively. A universal converse must cover all allowed lengths through the cap, including degenerate codes, and be strictly below $1539/8,31213/48,120185/64$ respectively, or improve any tighter established bound.

### Best known result

**Constructions.** The first two baselines are the reported $[[120,24,8]]$ and the 2026-12-01 QEC Challenge $[[252,36,12]]$ pair-partition code (exact X and Z distances 12, maximum check weight and total degree 6). The latter gives $36\cdot12^2/252=144/7$ and supersedes $50/3$. For 512 the QEC Challenge entry dated 2026-12-02 reports the pair-partition CPM code $[[512,64,16]]$, check weight and total degree 6, with exact X and Z distances 16. This gives 32, superseding 28. The external solver verdict is attributed to that entry. This calibration recomputes the efficiency, without rerunning its full distance search.

**Locality.** At distance at least two each nonfrozen coordinate needs both an X and a Z check, since otherwise a single-site Pauli would commute and be logical unless it is itself stabilized. A frozen site is locally preparable. The two checks overlap evenly, hence their union has size at most $6+6-2=10$. Use Corollary 34 and Theorem 35 of arXiv:2311.08653 with locality 10. Set $a=\lfloor(n-d+1)/10\rfloor$, $b=n-2(d-1)-a$. The ceiling on $k$ is $b-\lfloor b/10\rfloor$. The script maximizes the resulting integer relaxation over all lengths and distances (distance one separately), obtaining $21689/36,74529/32,461563/64$, all weaker than the following test.

**Check-weight LP.** A further test is the CSS weight enumerator relaxation of arXiv:2601.15446, Theorems IV.3–IV.5, optimizing over the two constituent dimensions. In particular for either check span of rank $r$ with check-span distribution $A$, independent generator products imply $\sum_{i=0}^{6m} A_i\ge\sum_{j=0}^m\binom{r}{j}$ for $0\le m\le\lfloor n/6\rfloor$. These necessary constraints supplement duality, nesting and distance. They do not enforce total degree. No numerical optimum of this LP is asserted here.

**Universal CSS converse.** Use the classical projection behind Sarvepalli and Klappenecker, Lemma 2 and Theorem 5. Write $r_X,r_Z$ for the two ranks and assume $r_X\ge r_Z$ by exchange. In $\ker H_Z$ clear the $r_X$ pivot coordinates using the rows of $H_X$, then delete the zero positions. This gives a binary linear $[m,k,\ge d]$ code for $m=n-r_X$ because a nonzero cleared vector cannot be an X stabilizer. Hence $2m-k\le n\le N$, even for degenerate codes.

Average over translates of a classical Hamming ball of radius $w\le m/2$ and volume $V$. Some translate contains $M\ge V/2^{m-k}$ words. After translating to zero let $a_j$ be their column sums. Summing ordered pair distances and using concavity with $\sum a_j\le Mw$ gives
$$M(M-1)d\le 2\sum_j a_j(M-a_j)\le 2M^2 w(m-w)/m.$$
Thus whenever $V>2^{m-k}$,
$$d\le\left\lfloor\frac{2w(m-w)V}{m(V-2^{m-k})}\right\rfloor.$$
Take the minimum with $m-k+1$ and over all such radii. Maximize $k d_{\rm bound}^2/(2m-k)$ over $1\le k\le m$, $2m-k\le N$. Exact integer enumeration yields the three thresholds in the statement, with relaxed maximizers $(2m-k,k,d_{\rm bound})=(144,38,27),(288,78,49),(512,130,86)$. These restrictions improve the review's sphere-packing comparison $225,7252/9,19375/8$. The relaxed tuples are not code constructions. Upper-to-lower ratios are about 15.03, 31.61 and 58.68 respectively.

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
- [Sarvepalli and Klappenecker, Lemma 2 and Theorem 5](https://arxiv.org/abs/0812.2674).
- [QEC Challenge 252-36-12 entry](https://qecchallenge.com/codes/252-36-12.html), 2026-12-01.

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/dcf4bad8f1a870f60fb0210c907cdaa600327dc1/proposals/maximum-efficiency-weight-6-degree-6-finite-qldpc-codes/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
