# Pauli settings for overlapping tomography at strengths three and four

### Field

Quantum Information & Computation — Quantum Measurement, Tomography & Quantum Simulation

### Statement

Consider an unknown $n$-qubit quantum state $\rho$ on $(\mathbb{C}^2)^{\otimes n}$. A **single-qubit Pauli product measurement setting** is a word $s = (s_0, \dots, s_{n-1}) \in \{X, Y, Z\}^n$, specifying that qubit $i$ is measured projectively in the eigenbasis of Pauli operator $s_i$. One setting $s$ simultaneously yields expectation values for every $k$-local Pauli observable $P = \bigotimes_{r=1}^k P_{i_r}$ ($0 \le i_1 < \dots < i_k < n$, $P_{i_r} \in \{X, Y, Z\}$) that is qubitwise compatible with $s$ (i.e., $s_{i_r} = P_{i_r}$ for all $r = 1, \dots, k$), as well as every lower-weight observable supported on a subset of those qubits.

A collection of $M$ settings $S = \{s^{(1)}, \dots, s^{(M)}\} \subset \{X, Y, Z\}^n$ is **tomographically complete for all $k$-qubit reduced density matrices** ($k$-body **quantum overlapping tomography**, Cotler & Wilczek, *Phys. Rev. Lett.* **124**, 100401, 2020) if and only if for every $k$-subset $\{i_1, \dots, i_k\} \subseteq \{0, \dots, n-1\}$ and every one of the $3^k$ local Pauli patterns $(P_1, \dots, P_k) \in \{X, Y, Z\}^k$, there exists at least one setting $s^{(m)} \in S$ satisfying $(s^{(m)}_{i_1}, \dots, s^{(m)}_{i_k}) = (P_1, \dots, P_k)$. Equivalently, $S$ is a ternary **covering array** $\mathrm{CA}(M; k, n, 3)$ of strength $k$, degree $n$, and alphabet $\{X, Y, Z\}$ (Hansenne et al., *Phys. Rev. Lett.* **135**, 060801, 2025).

Let $\phi_k(n) = \mathrm{CAN}(k, n, 3)$ denote the minimum number of single-qubit Pauli measurement settings $M$ required to cover all $\binom{n}{k} 3^k$ $k$-local Pauli observables on $n$ qubits, and define its asymptotic logarithmic growth constant
$$d(k, 3) := \limsup_{n \to \infty} \frac{\phi_k(n)}{\ln n}.$$


For $k=3,4$ determine this limsup and separately ask whether the liminf agrees. The finite targets are $\phi_3(40)$ and $\phi_4(100)$. Determine their exact values or improve the bounds below.

### Best known result

**Asymptotic benchmarks (natural logarithms).** Deletion gives $\phi_k(n)\ge3^{k-2}\phi_2(n-k+2)$, hence even the liminf is at least $3^{k-1}/(2\ln 2)$. For each independent block of $3^k$ rows $x\in\mathbb F_3^k$, column i has entries $v_i\cdot x+b_i$ with independent uniform nonzero vectors and uniform ternary shifts. For k prescribed columns of rank r a fixed pattern is missed with probability $1-3^{r-k}$. Starting at rank zero each next column has $3^r-1$ choices keeping the rank and $3^k-3^r$ raising it. This gives unconditional miss probabilities $368/1521,237289/864000$. Events on disjoint columns are independent. Dependency degree $O(n^{k-1})$ for the missing-pattern events and the symmetric local lemma give
$$d(3,3)\le54/\ln(1521/368),\qquad d(4,3)\le243/\ln(864000/237289).$$

 $\phi_3(14)=45$ is recorded in arXiv:2510.17596 Sec. 2. Deleting one column and conditioning on each symbol requires at least 15 rows per class for 11 or more remaining columns by arXiv:1901.03594 Sec. 4. Monotonicity gives $\phi_3(12)=\phi_3(13)=45$ too. Use $45\le\phi_3(40)\le85$ and $159\le\phi_4(100)\le604$, with upper schedules reported on QArena.

Fix any pair-symbol cell for strength four. The remaining 98 columns must have strength two there. If there were at most 16 rows, pad by repetition to 16. For each column order its three classes by sizes $a\le b\le c$. In a random permutation consider the event that the smallest class is entirely before or entirely after at least one other class. Such events for distinct columns are disjoint. Indeed for two ordered class pairs the two opposite cross intersections contain rows that would have to precede one another. Inclusion-exclusion gives
$$2/\binom{a+b}a+2/\binom{a+c}a-2/\binom{16}a-2/(\binom{16}a\binom{b+c}b).$$
The subtractions correspond to the smallest class extreme against both others, or wholly between them. The minimum over positive sizes is $361/30576$ at $(5,5,6)$, impossible for 98 disjoint events. Thus each cell needs at least 17 rows.

Encode each symbol by a planar unit vector at 120 degrees and concatenate the 100 vectors in each row. In the column Gram matrix each diagonal block is at least $76.5 I$ since each symbol occurs at least 51 times. Its trace is M, so its squared norm is at most $(M^2+(M-153)^2)/2$. Each off-diagonal block has Frobenius norm at most $M-153$ by cancellation of 17 complete copies. Trace $100M$ and rank at most M give $200M\le M^2+199(M-153)^2$, excluding 153 through 158.

### Why it matters

The rows count distinct product bases needed for complete marginal coverage. Repetitions for statistical precision are a separate resource.

### How an answer can be checked

For exact finite answers supply schedules and matching lower bounds. For partial results improve a stated endpoint strictly. Use `python3 verify.py --check-json candidate.json --strength 3` for 40 columns, or strength 4 for 100. Input is a JSON object with `settings` an array of XYZ strings. The verifier checks coverage and dimensions. Compare the number of rows to the stated records separately. For the limsup give matching bounds, or improve the deletion or shifted nonzero-column block constants with proof.

### Sources

- K. Hansenne, R. Qu, L. T. Weinbrenner, C. de Gois, H. Wang, Y. Ming, Z. Yang, P. Horodecki, W. Gao, and O. Gühne, *Optimal Overlapping Tomography*, Phys. Rev. Lett. **135**, 060801 (2025), https://doi.org/10.1103/t6qb-kdcp, https://arxiv.org/abs/2408.05730 (Appendix A.5).
- J. Cotler and F. Wilczek, *Quantum Overlapping Tomography*, Phys. Rev. Lett. **124**, 100401 (2020), https://doi.org/10.1103/PhysRevLett.124.100401, https://arxiv.org/abs/1908.02754.
- X. Bonet-Monroig, R. Babbush, and T. E. O'Brien, *Nearly Optimal Measurement Scheduling for Partial Tomography of Quantum States*, Phys. Rev. X **10**, 031064 (2020), https://doi.org/10.1103/PhysRevX.10.031064, https://arxiv.org/abs/1908.05628.
- H.-Y. Huang, R. Kueng, and J. Preskill, *Predicting Many Properties of a Quantum System from Very Few Measurements*, Nature Physics **16**, 1050–1057 (2020), https://doi.org/10.1038/s41567-020-0932-7, https://arxiv.org/abs/2002.08953.
- A. Zhao, N. C. Rubin, and A. Miyake, *Fermionic Partial Tomography via Classical Shadows*, Phys. Rev. Lett. **127**, 110504 (2021), https://doi.org/10.1103/PhysRevLett.127.110504, https://arxiv.org/abs/2010.16094.
- B. Wu, J. Sun, Q. Huang, and X. Yuan, *Overlapped grouping measurement: A unified framework for measuring quantum states*, Quantum **7**, 896 (2023), https://doi.org/10.22331/q-2023-01-13-896.
- L. Gargano, J. Körner, and U. Vaccaro, *Sperner capacities*, Graphs and Combinatorics **9**, 31–46 (1993), https://doi.org/10.1007/bf01195325.
- K. Sarkar and C. J. Colbourn, *Upper Bounds on the Size of Covering Arrays*, SIAM J. Discrete Math. **31**, 1277–1293 (2017), https://doi.org/10.1137/16m1067767, https://arxiv.org/abs/1603.07809.
- J. I. Kokkala, K. Meagher, R. Naserasr, K. J. Nurmela, P. R. J. Östergård, and B. Stevens, *On the structure of small strength-2 covering arrays*, J. Comb. Des. **28**, 5–24 (2020), https://doi.org/10.1002/jcd.21671, https://arxiv.org/abs/1901.03594.
- T. N. Sitjar, *New Upper Bounds for Covering Arrays of Strengths 3 to 6* (2026), https://doi.org/10.2139/ssrn.7772202.
- Live exact-verification benchmark record: QArena `pcover` board (`pc3-n40`: $85$ settings; `pc4-n100`: $604$ settings, accessed December 19, 2026), https://qarena.ai/b/pcover.
- [Francetić and Stevens](https://arxiv.org/abs/1503.08876v1), Lemma 14 and Table 1.
- [arXiv:2510.17596v1](https://arxiv.org/abs/2510.17596v1), Sec. 2 and [arXiv:1901.03594](https://arxiv.org/abs/1901.03594), Sec. 4.
- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3721#issuecomment-7888038260).

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/dcf4bad8f1a870f60fb0210c907cdaa600327dc1/proposals/minimum-pauli-settings-k-body-overlapping-tomography/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
