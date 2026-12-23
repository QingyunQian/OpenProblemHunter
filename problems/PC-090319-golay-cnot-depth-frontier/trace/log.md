# Research and Computation Log — PC-90319 (`g_G(5) >= 37`)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

This log records the chronological mathematical derivations, numerical explorations, negative/diagnostic discoveries, and exact integer verification steps leading to Theorem 1, Corollary 2, and Theorem 3 ($g_G(5) \ge 37$) for Physics Commons problem `PC-90319` (`#3029`).

---

## Phase 1: Baseline Audit and Problem Formulation

1. Reviewed the problem statement in `#3029`, the cubic core multigraph framework of Zhang and Cui (`#3190`, $g_G(\infty) \ge 35$), the 4-vertex tree heptad-overlap extension in `#3938` ($506 \le 21 p \implies p \ge 26 \implies g_G(\infty) \ge 36$, discharging rate $21/11 \approx 1.909091$), and Anson Ye's depth-4 obstruction ($g_G(4) = \infty$, $D_{\min} = 5$).
2. Verified both published upper-bound benchmark circuits (Gülebay 2026, Tables 6 and 7: $43$ CNOTs at depth $6$, and $45$ CNOTs at depth $5$) against the exact cyclic Golay stabilizer tableau and contracted them to cubic core multigraphs:
   - `Gulebay-43-d6`: $M = 43$, $p = 40$, $n_2 = 5$ ($n_2^{\mathrm{other}} = 4, n_{2,33} = 1$).
   - `Gulebay-45-d5`: $M = 45$, $p = 44$, $n_2 = 6$ ($n_2^{\mathrm{other}} = 5, n_{2,33} = 1$).

---

## Phase 2: Golay Cut-Rank Obstructions and Multigraph Folding Audit

1. Constructed the exact cyclic $[23, 12, 7]_2$ Golay code $C_{23}$ and $[23, 11, 8]_2$ dual $B = C_{23}^\perp$ and computed exact intersection spectra ($|H_1 \cap H_2| \in \{1, 3\}$, $|O_1 \cap O_2| \in \{0, 2, 4\}$, $|H \cap O| \in \{0, 2, 4\}$) and union cut-ranks ($E(H_1 \cup H_2) \in \{8, 10\}$).
2. Proved the outward-terminal drop lemmas for induced 5-vertex and 6-vertex trees:
   - $\sigma(T_5) \le 8$ (ruling out $\sigma(T_5) = 9$, since $O \cup \{a\}$ has $Q \ge 3$ outward terminals forcing an outward terminal $x \in O$ whose removal leaves an 8-set of cut-rank $8 > 7$).
   - $\sigma(T_6) \le 10$ (ruling out $\sigma = 12$ via $O_1 \cup O_2$ with $|O_1 \cap O_2| = 4$ and $\sigma = 11$ via $H_1 \cup H_2$ with $|H_1 \cap H_2| = 3$, both contradicting $E \le 8$ upon dropping outward terminals).
   - No $\sigma(T_6) = 10$ containing a score-7 $T_4$ (since $E(H \cup \{a, b, c\}) = 9 > 8$ for all $\binom{16}{3} = 560$ triples outside a heptad $H$).
3. **Critical bug caught during multigraph folding check:** An early candidate rule attempting to forbid a specific 6-vertex pattern with weight-2 chords failed on the 6-cycle $C_6$ (and 3 other unicyclic $n = 6, m = 6$ graphs) where $\sigma(T_6) = 10$ occurs via a weight-2 chord around an octad ($T_{\max}(G[S]) = 8$). We therefore replaced ad-hoc folding assumptions with an exhaustive machine enumeration of **all 99 isomorphism classes** of connected cyclic subcubic multigraphs on $n \in \{2, 3, 4, 5, 6\}$ vertices (`2 + 3 + 10 + 20 + 64 = 99`). This exhaustively confirmed:
   - For all $n \le 5$: $\max \sigma(T_4) \le 6$, $\max \sigma(T_5) \le 7$, $\max \sigma(T_6) \le 8$.
   - For $n = 6$: $\max \sigma(T_4) \le 7$, $\max \sigma(T_5) \le 8$, $\max \sigma(T_6) \le 10$, and $\sigma(T_6) = 10$ with a score-7 $T_4$ occurs *only* on the 4 unicyclic $n = 6, m = 6$ graphs with $b = 6, T_{\max} = 8$ (an octad $O$), which is ruled out because no heptad $H$ can lie inside an octad $O$ ($|H \cap O| \in \{0, 2, 4\}$).
4. Established Theorem 3.2 (Heptad-Union and Zero-Edge Heptad Separation) across both 10-node radius-2 vertex stars and 14-node edge-centered unfolded trees, closing all vertex-overlap and cross-edge cases.

---

## Phase 3: Exact LP Hierarchy (`L1.5 -> L2`) and Discovery of the Sink-Edge Shadow Price

1. Built the exact 2-step discharging graph:
   - $73$ legal 1-step profiles, $15{,}410$ legal radius-2 vertex stars, $23{,}375$ distinct 2-step half-edges, and $366{,}220$ legal unordered 2-step edges.
2. Solved the primal-dual discharging LP hierarchy to machine precision using diagonally preconditioned Chambolle–Pock PDHG (after diagnosing and replacing an initial non-convergent naive edge projection):
   - 1-step baseline (`#3938`): $21/11 \approx 1.909091$.
   - 1.5-step LP: $15/8 = 1.875000$.
   - Full 2-step LP (`L2_FULL`): exact optimum $35/19 \approx 1.842105$ (primal-dual residual $4.9 \times 10^{-16}$).
3. **Key structural diagnostic:** Even removing all score-7 4-trees (`L2_NO7`) yielded an explicit 22-vertex periodic cubic multigraph achieving $20/11 \approx 1.818182$ with $s_v \in \{1, 2\}$, $t_e \in \{0, 1\}$, and **zero weight-2 edges** ($n_2 = 0$), explaining why static local discharging alone without edge-weight / sink-gate coupling cannot cross the $23/13 \approx 1.769231$ barrier needed for $p \ge 28$ ($g_G(\infty) \ge 37$).
4. **Breakthrough insight:** Every primal extremal of `L2_FULL` at $35/19$ has $n_2 = 0$, whereas every **sink gate** of an actual unitary circuit contracts to a distinct weight-2 edge ($n_2 \ge n_{\mathrm{sink}}$, Lemma 5.1)! Solving the parametric LP with explicit shadow weights on $n_2^{\mathrm{other}}$ and $n_{2,33}$ uncovered sharp positive shadow prices:
   - Uniform $t = 2$ breakpoint: $c_{\mathrm{all}}^* = 52/57 \approx 0.9123$.
   - Separate $(t, s, u) = (2, 3, 3)$ breakpoint: $c_{33}^* \approx 1.49$.
   - Choosing rational weights $c_{\mathrm{other}} = 3/4$ and $c_{33} = 5/4$ at exact integer denominator $D = 760 = 40 \times 19$ and taking $q(h) = \lfloor 760\,\psi(h) \rfloor$ produced an exact integer potential certificate (`cert_L2_D760.txt`, $23{,}375$ integers in $[-1026, 1024]$) satisfying:
     - $q(h_L) + q(h_R) \le 0$ on all $366{,}220$ legal 2-step edges, and
     - $w_{\mathrm{eff}}(st) - \sum_{i=0}^2 q(h_i) \le 1403$ on all $15{,}410$ legal radius-2 stars,
     proving Theorem 1: $34960 + 570\, n_2^{\mathrm{other}} + 950\, n_{2,33} \le 1403\, p$.

---

## Phase 4: Depth-5 Reverse-Depth DAG Closure ($g_G(5) \ge 37$)

1. Applied Theorem 1 at $p \le 26$ ($M \le 36$):
   - $24 \times 1403 = 33672 < 34960 \implies p = 26, M = 36$.
   - $26 \times 1403 - 3 \times 570 = 34768 < 34960 \implies n_{\mathrm{sink}} \le n_2 \le 2$.
   - $26 \times 1403 - 2 \times 950 = 34578 < 34960 \implies n_{2,33} \le 1$.
2. Combined Corollary 2 with reverse-depth counting in any depth-5 23-qubit circuit ($k_1 = n_{\mathrm{sink}}$, $k_j \le 2 k_{j-1}$, $k_5 \le m_1 \le 11$, $k_4 + k_5 \le m_1 + m_2 \le 22$):
   - $n_{\mathrm{sink}} = 1 \implies M \le 1 + 2 + 4 + 8 + 11 = 26 < 36$.
   - $n_{\mathrm{sink}} = 2 \implies M \le 2 + 4 + 8 + 22 = 36$, with equality forcing $m_1 = m_2 = 11, m_3 = 8, m_4 = 4, m_5 = 2$. Every Layer-5 sink gate receives two inputs from two distinct Layer-4 gates whose unused outputs are final terminals; verifying survival of the four Layer-4 vertices under all contractions (suppression, leaf absorption, and self-loop elimination) forces $s_v = 3$ at all four endpoints, giving $n_{2,33} \ge 2$, contradicting Corollary 2.
   - Hence $g_G(5) \ge 37$.

---

## Phase 5: Parallel Upper-Bound Exploration and Standalone Pure-Python Verification

1. In parallel, ran multi-core C++20 upper-bound synthesis searches exploring both general non-CSS Clifford reverse synthesis (arbitrary local Cliffords + `CX`/`CZ`) and monotonic octad-basis evolutionary beam search (`beam = 10,000`–`60,000`). These independently reproduced both published records (`43` CNOTs at depth `6` across 80+ distinct octad bases, and `45` CNOTs at depth `5` across 60 distinct depth-5 octad bases) without finding a verified witness strictly below `(43, d6)` or `(45, d5)`.
2. Implemented `verify_all.py` in pure Python 3 stdlib (zero external libraries, exact integer arithmetic throughout certification) and executed the complete verification suite end-to-end, confirming all Golay lemmas, all 99 cyclic multigraphs, all 15,410 stars, all 366,220 2-step edges, both published positive-control circuits, and all three negative controls pass deterministically.
