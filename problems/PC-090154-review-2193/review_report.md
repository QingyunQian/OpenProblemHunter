# Independent Review Report: Physics Commons #2193 (`PC-90154`)

- **Problem:** [#1805 (`PC-90154`)](https://github.com/OpenRSI-Foundation/physics-commons/issues/1805) — *Does every set of large Pauli expectations admit a polynomial fractional coloring?*
- **Solution under review:** [#2193](https://github.com/OpenRSI-Foundation/physics-commons/issues/2193) — *A Pauli fractional coloring exponent above 2.088993 and a simultaneous cover criterion* (`partial result`)
- **Pinned materials:** [`DelicateNorman/pc-90154@a4384ee`](https://github.com/DelicateNorman/pc-90154/tree/a4384ee604ea21688873ac57fbeb48a6e3f7ba6d)
- **Verdict:** **Confirmed correct**

---

## 1. Problem vs. Solution Alignment and Literature Verification

1. **Alignment with `#1805` (`PC-90154`):**
   - Problem `#1805` asks whether there exist state-, dimension-, and threshold-independent constants $C, \kappa > 0$ such that for every $n$-qubit state $\rho$ and threshold $0 < \epsilon < 1$, the anticommutation graph $G(B_\epsilon(\rho))$ on $B_\epsilon(\rho) = \{P \in \{I, X, Y, Z\}^{\otimes n} : |\operatorname{Tr}(\rho P)| \ge \epsilon\}$ admits a fractional cover of total weight $\le C \epsilon^{-\kappa}$.
   - Submission `#2193` explicitly claims a **partial result** (`Claim: partial result`), proving:
     1. **Theorem 1:** For every $0 < \epsilon < 1$, some finite instance requires fractional cover cost $\ge \epsilon^{-s}/12$ with $s = \log(12)/\log(40218/12241) > 2.088993$ (and $\ge 12^m$ at $\epsilon = b^m$, $m \ge 1$), improving the cited anti-heptagon exponent $\approx 2.07598$. For the base 7-qubit state at threshold $b = 12241/40218$, the full retained graph has 97 vertices and $\chi = \chi_f = 12$.
     2. **Theorem 2:** For any fixed $k > 0$, a universal upper bound $F(\epsilon) \le C \epsilon^{-k}$ holds if and only if every state admits a single probability distribution over pairwise commuting sets with $\Pr[P \text{ included}] \ge |\operatorname{Tr}(\rho P)|^k$ simultaneously for all $P \in \{I,X,Y,Z\}^{\otimes n}$, in which case $C = 1$ suffices at the same exponent $k$.
   - The authors explicitly state that whether any finite exponent suffices remains open. The scope, definitions, and verification criteria match `#1805` completely.

2. **Literature Check:**
   - **Stempin, Llorens, and Huber, `arXiv:2608.20113` (20 Aug 2026):** Opened and verified Sections 4–7, Eq. (18) (`T lex R` register realization), Theorem 4 & Corollary 5 (anti-heptagon $C_7$ with $\chi_f = 7/2$, $a = (1 + 2\sqrt{2})/7$, and scaling $\Omega(\epsilon^{-2.07598})$), Theorem 6 ($\beta$-amplification via Threshold Lemma 7), and Section 7 Question 8 (open polynomial-exponent question).
   - **Xu et al., `arXiv:2511.13531`:** Opened and verified Eqs. (48)–(49), defining $\beta(G, w, k) = \max_\rho \sum_i w_i |\langle S_i \rangle_\rho|^k$ and proving $\lim_{k \to \infty} \beta(G, w, k) = \alpha(G, w)$.
   - **`proof.pdf` vs. `proof.md`:** Extracted the full 3-page text of `proof.pdf` with `pdftotext -layout`; all theorem statements, equations, and numerical values match `proof.md` verbatim.

---

## 2. Line-by-Line Mathematical Proof Audit (`proof.md` §§1–4)

### Section 2: Seven-qubit certificate (`proof.md` lines 47–113)
- **Pauli expectation formula (lines 69–74):** With $Y = iXZ$ (indeed $iXZ|0\rangle = i|1\rangle = Y|0\rangle$ and $iXZ|1\rangle = -i|0\rangle = Y|1\rangle$) and $h = |\operatorname{supp}(x) \cap \operatorname{supp}(z)|$, $P = i^h X^x Z^z$ maps $|j\rangle \mapsto i^h (-1)^{z\cdot j} |j \oplus x\rangle$, so
  $$N_P = v^* P v = i^h \sum_{j=0}^{127} (-1)^{z\cdot j} \overline{v_{j\oplus x}} v_j$$
  is exact. Dividing by $D = v^* v > 0$ yields $\operatorname{Tr}(\rho P) = N_P / D$ for the rank-1 Hermitian PSD trace-1 state $\rho = v v^* / D$.
- **24-word circulant graph $G_{24}$ (lines 49–65):** Two words anticommute iff their cyclic distance modulo 24 lies in $\{1, \dots, 8\}$. Any three pairwise commuting words on the 24-cycle would have three circular gaps summing to 24, forcing at least one gap $\le 8$, a contradiction. Thus $\alpha(G_{24}) = 2$. Antipodal pairs $\{i, i+12\}$ commute (distance 12), giving a 12-coloring ($\chi \le 12$); dual weight $1/2$ per vertex gives total dual weight $24/2 = 12$ with maximum commuting-set weight $2 \cdot (1/2) = 1$, proving $\chi_f(G_{24}) = \chi(G_{24}) = 12$.
- **Full 97-vertex graph at threshold $b = 12241/40218$ (lines 83–90):** All $4^7 = 16,384$ strings are checked; 97 qualify (`IIIIIII` plus 96 non-identity strings partitioned in `groups.json` into 12 pairwise commuting classes of sizes $8, 9, 6, 8, 6, 8, 8, 10, 7, 10, 9, 7$). Placing `IIIIIII` (which commutes with all Pauli strings) in class 0 gives $\chi(G_{97}) \le 12$, while the 24-word subgraph gives $\chi_f(G_{97}) \ge \chi_f(G_{24}) = 12$. Hence $\chi(G_{97}) = \chi_f(G_{97}) = 12$.
- **Rational exponent check (lines 98–112):** For $x > 1$ and $u = (x-1)/(x+1) \in (0,1)$, $\log x = 2 \sum_{j=0}^\infty u^{2j+1}/(2j+1)$ gives strict bounds $L(x) < \log x < U(x)$ where $L$ sums $j=0,\dots,13$ and $U(x) = L(x) + 2 u^{29}/(29(1-u^2))$. Writing $\log 12 = 3\log 2 + \log(3/2)$ and $\log(1/b) = \log 2 + \log(20109/12241)$ with $3M - K = 911007 > 0$ for $M = 10^6, K = 2088993$, the rational inequality $(3M-K)L(2) + M L(3/2) - K U(20109/12241) > 1/1000$ rigorously certifies $s > 2.088993$.

### Section 3: Variable-depth tree amplification and threshold rounding (`proof.md` lines 114–153)
- **Divergence & commutation (lines 124–130):** In any finite rooted tree whose internal nodes each branch over the same alphabet $\mathcal{A}$ of distinct Pauli words on independent tensor-product registers of $\rho_0$, no leaf is a proper prefix of another. Two distinct leaves diverge at a unique first internal node $u^*$, carry identical letters on earlier registers, distinct letters $P \ne P'$ on $R_{u^*}$, and act on disjoint subtrees thereafter. Hence their Pauli tensors are distinct, have expectation magnitude equal to the product of letter magnitudes along the path, and commute iff $P$ and $P'$ commute.
- **Inductive dual feasibility (lines 131–138):** For weights $y_P \ge 0$ with $\alpha_{\mathcal{A}}(y) \le 1$, assigning each leaf $t$ the product $Y_t$ of path weights gives total weight $\le 1$ on every commuting leaf subset $\mathcal{C}$: occupied first letters at the root form a commuting subset of $\mathcal{A}$, and within each occupied branch the tail sub-tree induction yields weight $\le 1$. Extending by zero outside the leaves preserves dual feasibility on $G(B_\epsilon(\rho_T))$ whenever all leaves qualify.
- **Uniform depth-$m$ and edge cases (lines 140–153):**
  - For $m \ge 1$, the 24-ary tree of depth $m$ uses $(24^m - 1)/23$ internal registers ($7(24^m - 1)/23$ qubits), every leaf has magnitude $\ge b^m$, and dual weight $y_P = 1/2$ yields $\chi_f \ge 12^m$ (exact on the leaf subgraph via color tuple $(i_1 \bmod 12, \dots, i_m \bmod 12)$).
  - For arbitrary $0 < \epsilon < 1$, setting $m = \lfloor \log(1/\epsilon)/\log(1/b) \rfloor$ implies $b^{m+1} < \epsilon \le b^m$, so $\epsilon^{-s}/12 < b^{-(m+1)s}/12 = 12^m$. For $m \ge 1$ all leaves qualify; for $m = 0$ ($b < \epsilon < 1$), $\epsilon^{-s}/12 < 1$ and the 1-qubit identity gives $\chi_f \ge 1 > \epsilon^{-s}/12$. No degeneracy or optimality assumption on the 24 expectations is needed.

### Section 4: Simultaneous cover criterion (`proof.md` lines 155–216)
- **Direction ($\Leftarrow$) and Inequality (1) equivalence (lines 157–176):**
  - For a fixed $n$-qubit state, $K = \operatorname{conv}\{\mathbf{1}_S : S \subseteq \{I,X,Y,Z\}^{\otimes n} \text{ pairwise commuting}\} \subset \mathbb{R}^{4^n}$ is nonempty, compact, and downward closed in $\mathbb{R}_{\ge 0}^{4^n}$ (decreasing marginals by independent thinning preserves commutation).
  - If $x = (a_P^k)_P \notin K$, the closest point $z \in K$ to $x$ in Euclidean norm satisfies $z \le x$ (otherwise replacing $z_P$ by $x_P$ would strictly decrease $\|x-z\|_2$ while staying in $K$ by downward closure). Setting $w = x - z \ge 0$, first-order optimality along segments in $K$ gives $w \cdot u \le w \cdot z < w \cdot x$ for all $u \in K$, violating (1): $\sum_P w_P a_P^k \le \alpha(w)$.
  - Conversely, if (1) holds, then $x \in K$, so there is a simultaneous distribution $\mu$ with $\Pr[P \in S] \ge a_P^k$. Intersecting sampled sets with $B_\epsilon(\rho)$ and scaling weights by $\epsilon^{-k}$ produces a valid fractional cover of total weight $\le \epsilon^{-k}$ for every $\epsilon \in (0, 1)$, yielding $C = 1$.
- **Direction ($\Rightarrow$) via reduction and stopping tree (lines 178–207):**
  - If (1) fails at some finite $(n, \rho, w)$, discarding $w_P = 0$ and $a_P = 0$ preserves strict violation.
  - For any $P$ with $a_P = |\operatorname{Tr}(\rho P)| = 1$, $\rho$ is supported on a single $\pm 1$ eigenspace of $P$ ($P\rho = \rho P = \pm\rho$); any anticommuting $Q$ satisfies $\operatorname{Tr}(\rho Q) = \pm \operatorname{Tr}(P\rho Q) = -\operatorname{Tr}(\rho Q) = 0$, so $P$ commutes with every remaining letter ($a_Q > 0$). Thus deleting $a_P = 1$ subtracts $\sum_{a_P=1} w_P$ identically from both sides, leaving a nonempty residual alphabet $\mathcal{A}$ with $0 < l \le a_P \le h < 1$ and $\alpha_{\mathcal{A}}(w) > 0$.
  - Dividing by $\alpha_{\mathcal{A}}(w)$ gives $y_P > 0$ with $\alpha_{\mathcal{A}}(y) = 1$ and $\sum_{\mathcal{A}} y_P a_P^k > 1$. Continuity and strict monotonicity give a unique $r > k$ with $\sum_{\mathcal{A}} y_P a_P^r = 1$.
  - For any $0 < \epsilon < l$, branching whenever path magnitude $A \ge \epsilon/l$ guarantees the root ($A = 1 > \epsilon/l$) expands, termination occurs in finite depth (since $A \le h^j \to 0$), and every leaf $t$ satisfies $\epsilon \le A_t < \epsilon/l$. Conservation $\sum_{t} Y_t A_t^r = 1$ yields $\sum_t Y_t \ge (l/\epsilon)^r$. By §3, $F(\epsilon) \ge (l/\epsilon)^r$, contradicting $F(\epsilon) \le C \epsilon^{-k}$ as $\epsilon \downarrow 0$.
- **Slope limit remark (lines 209–215):** Both $\limsup$ and $\liminf$ of $\log F(\epsilon)/\log(1/\epsilon)$ equal the infimum of admissible exponents $\kappa^* \in (0, \infty]$; if $\kappa^* < \infty$, taking limits in (1) shows $\kappa^*$ itself is admissible with $C = 1$. Every step of the proof is complete and rigorous.

---

## 3. Author Replay and Independent Verification Summary

All computations were executed on a multi-core Linux server (`OPENBLAS_NUM_THREADS=1`, Python 3.12+, NumPy 2.4.3, SciPy 1.17.1). Full verbatim logs are recorded in `replay_output.txt`.

1. **Author Code Replay (`verify.py`, `independent.py`, `controls.py`):**
   - `python3 -BIS verify.py`: exit `0` (`1.47s`)
   - `python3 -BIS independent.py`: exit `0` (`3.44s`)
   - `python3 -BIS controls.py`: exit `0` (`6.91s`)
   - Concatenated stdout matches the author's `check_output.txt` with `0` differences (`diff -u`).

2. **Independent From-Scratch Verification (`python3 -B independent_check.py`, exit `0`, `6.73s`):**
   - **Data integrity:** Verified SHA-256 digests of `seed.json` (`ca80566e...`) and `groups.json` (`d226f923...`).
   - **Density matrix reconstruction:** Rebuilt the $128 \times 128$ Hermitian matrix $\tilde{\rho} = v v^*$ in exact Gaussian integers ($D = 999999999999912163565984$) and verified $\rho = \tilde{\rho}/D$ has $\lambda_{\min} = -5.69 \times 10^{-16}$, 127 zero eigenvalues, $\lambda_{\max} = 1.000000000000$, and $\operatorname{Tr}(\rho) = 1$.
   - **All 16,384 Pauli strings:** Evaluated $\operatorname{Tr}(\tilde{\rho} P)$ via explicit $2 \times 2$ Kronecker matrix representation (cross-checked on the 24 words with dense `np.kron` matrices), confirming 97 retained strings at $12241/40218$, minimum numerator `304366204874483458631590` at index 14 (`IIIYYXZ`), and scaled slack `27643050945034076476 > 0`.
   - **Exact graph LP & dual over all MIS:** Computed anticommutation via $2 \times 2$ matrix multiplication; enumerated all 84 maximal independent sets of $G_{24}$ and all 53,628 maximal independent sets of the 96 non-identity vertices of $G_{97}$ via Bron–Kerbosch. SciPy HiGHS LP independently gave $\chi_f(G_{24}) = 12.000000000000$ and $\chi_f(G_{97}) = 12.000000000000$, and exact integer checks confirmed $\max_{S \in \text{MIS}} |S \cap V_{24}| = 2$ across all 53,628 MIS (so $y = 1/2$ on $V_{24}$ is dual feasible on $G_{97}$), matching the 12-coloring in `groups.json`.
   - **Exponent & threshold sweep:** 100-digit `Decimal` gave $s = 2.088993001345370372... > 2.088993$ (gap $1.345370 \times 10^{-9}$), confirmed by a 40-term rational arctanh bound and tested at 514 thresholds $\epsilon \in (0, 1)$ including adversarial boundary perturbations near $b, b^2, b^3, 1$.
   - **Depth-2 realization:** Built all 576 words on 175 qubits explicitly, verifying distinctness, exact edge correspondence to $G_{24} \star G_{24}$ over all 165,600 pairs, $\min |a|/b^2 = 1.000000004516 > 1$, and valid 144-coloring.
   - **Theorem 2 LP & stopping trees:** Verified the LP criterion on a 1-qubit symmetric state ($t = 1.056467, 1.000000, 1.000000$ at $k = 1.9, 2.0, 2.01$; non-identity LP $0.994522$ at $k = 2.01$), a 2-qubit mixed magnitude-1 state (36 leaves, $r = 2.0$), the 3-qubit anti-heptagon ground state ($r = 2.07598028$), and the 7-qubit seed state at $k = 2.088993, \epsilon = 0.08$ (depth-2 tree, 576 leaves, $r = 2.08899301$).
   - **Negative controls:** Confirmed threshold tightening between index 14 and the second-smallest expectation leaves 23 words with $\chi_f = 11.5 < 12$; threshold `12242/40218` drops all 24 words; depolarizing noise $p = 10^{-7}$ gives $\min a = 0.3043661744 < b$; flipping $v_0$ sign gives $\min a = 0.2497941151 < b$; and moving a word across classes in `groups.json` creates an anticommuting edge.
