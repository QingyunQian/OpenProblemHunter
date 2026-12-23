# Exact Constructive Lower Bounds for $E_{6,6}(N)$ at $N = 144, 288, 512$ via Symplectic-Involution Acyclic-Forest Lifted CSS Codes

## 1. Problem Statement and Main Results

Let $\mathcal{C} = [[n, k, d]]_2$ be a binary Calderbank-Shor-Steane (CSS) quantum error-correcting code specified by binary parity-check matrices $H_X \in \mathbb{F}_2^{m_X \times n}$ and $H_Z \in \mathbb{F}_2^{m_Z \times n}$ satisfying $H_X H_Z^T = 0 \pmod 2$, with logical dimension
$$k = n - \operatorname{rank}_{\mathbb{F}_2}(H_X) - \operatorname{rank}_{\mathbb{F}_2}(H_Z) \ge 1$$
and exact minimum distance
$$d = \min(d_X, d_Z), \qquad d_X = \min_{v \in \ker(H_Z) \setminus \operatorname{row}(H_X)} \operatorname{wt}(v), \qquad d_Z = \min_{w \in \ker(H_X) \setminus \operatorname{row}(H_Z)} \operatorname{wt}(w).$$
We say that $\mathcal{C}$ is a **weight-6, degree-6 CSS quantum LDPC code** if:
1. Every row of $H_X$ and every row of $H_Z$ has Hamming weight at most $6$.
2. Every physical qubit $q \in \{0, \dots, n-1\}$ has total check degree $\deg_X(q) + \deg_Z(q) \le 6$.

Define the finite-length weight-6, degree-6 rate-distance efficiency function
$$E_{6,6}(N) := \max \left\{ \frac{k d^2}{n} : \exists\text{ weight-6, degree-6 CSS code } [[n, k, d]]_2 \text{ with } 1 \le n \le N \right\}.$$

**Theorem 1 (Constructive Improvements at $N = 144, 288, 512$).**
There exist explicit weight-6, degree-6 binary CSS quantum LDPC codes with exact certified distances establishing strict improvements over all three published constructive benchmarks of `PC-090526` (`#3719`):

1. **$N = 144$:** A cyclic $\mathbb{Z}_{10}$ symplectic-involution lift of a $6 \times 14$ protograph yields an exact $[[140, 20, 10]]_2$ code with $d_X = d_Z = 10$, proving
   $$E_{6,6}(144) \ge \frac{20 \cdot 10^2}{140} = \frac{100}{7} \approx 14.285714 > \frac{64}{5} = 12.800000 \quad (+11.61\%).$$
2. **$N = 288$:** A cyclic $\mathbb{Z}_{16}$ symplectic-involution lift of an $8 \times 18$ acyclic-forest protograph yields an exact $[[288, 32, 14]]_2$ code with $d_X = d_Z = 14$, proving
   $$E_{6,6}(288) \ge \frac{32 \cdot 14^2}{288} = \frac{196}{9} \approx 21.777778 > \frac{144}{7} \approx 20.571429 \quad (+5.86\%).$$
3. **$N = 512$:** A cyclic $\mathbb{Z}_{23}$ symplectic-involution lift of a $10 \times 22$ acyclic-forest protograph yields an exact $[[506, 46, 19]]_2$ code with $d_X = d_Z = 19$, proving
   $$E_{6,6}(512) \ge \frac{46 \cdot 19^2}{506} = \frac{361}{11} \approx 32.818182 > 32.000000 \quad (+2.56\%).$$

Furthermore, the same $\Delta = 2$ symplectic-involution acyclic-forest construction generates a strictly increasing finite-length efficiency ladder at $N = 512$ across protograph sizes $r \times (2r+2)$ for $r = 7, 8, 9, 10$:

| Step | Protograph $r \times c$ | Lifting Group $G$ | Code $[[n, k, d]]_2$ | Exact $kd^2/n$ | Decimal | Gain vs $32$ |
|---|---|---|---|---|---|---|
| Prior record | $7 \times 16$ | $\mathbb{Z}_{32}$ | $[[512, 64, 16]]$ | $32$ | $32.000000$ | baseline |
| Ladder step #1 | $8 \times 18$ | $\mathbb{Z}_{28}$ | $[[504, 56, 17]]$ | $289/9$ | $32.111111$ | $+0.35\%$ |
| Ladder step #2 | $9 \times 20$ | $\mathbb{Z}_5 \times \mathbb{Z}_5$ | $[[500, 50, 18]]$ | $162/5$ | $32.400000$ | $+1.25\%$ |
| **New $N=512$ record** | **$10 \times 22$** | **$\mathbb{Z}_{23}$** | **$[[506, 46, 19]]$** | **$361/11$** | **$32.818182$** | **$+2.56\%$** |

All five codes are explicitly stored in `codes/*.json`, satisfy exact row weight $6$ on every check and total degree $\deg_X(q) + \deg_Z(q) \le 6$ on every qubit, possess exact symplectic self-duality $H_Z \cong H_X$, and have their exact distances $d_X = d_Z = d$ independently certified with zero symmetry assumptions.

---

## 2. Algebraic Construction: Symplectic-Involution Protograph Lifting over Finite Abelian Groups

### 2.1 Pair-Partition Abelian Lifting

Let $P_X, P_Z \in \{0, 1\}^{r \times c}$ be binary protograph matrices with constant row weight $6$, column degrees $d_X(u), d_Z(u) \in \{2, 3\}$ satisfying $d_X(u) + d_Z(u) \le 6$, and even row overlaps $|P_X[i] \cap P_Z[j]| \in \{0, 2, 4\}$ for all $0 \le i, j < r$. Following the pair-partition framework of Okada and Kasai (`arXiv:2607.14091`), partition every nonempty overlap $P_X[i] \cap P_Z[j]$ into disjoint unordered column pairs $\{u, v\}$, forming a collection $\mathcal{P}$ of quadruples $(i, j; u, v)$.

Let $G$ be a finite abelian group of order $|G| = P$ (written additively; either cyclic $\mathbb{Z}_P$ or a finite abelian product $\mathbb{Z}_{P_1} \times \mathbb{Z}_{P_2}$). Assign each nonzero entry $(i, u)$ of $P_X$ a group shift $e_{i,u} \in G$ and each nonzero entry $(j, u)$ of $P_Z$ a shift $d_{j,u} \in G$. Lifting each $1$ at $(i, u)$ to the regular permutation matrix $M(e_{i,u}) \in \mathbb{F}_2^{P \times P}$ (sending $g \mapsto g + e_{i,u}$) yields binary parity-check matrices $H_X, H_Z \in \mathbb{F}_2^{(rP) \times (cP)}$ of block length $n = cP$.

**Lemma 2 (Pair-Partition Orthogonality).**
If every pair $(i, j; u, v) \in \mathcal{P}$ satisfies the linear cocycle condition
$$e_{i, u} - d_{j, u} = e_{i, v} - d_{j, v} \quad \text{in } G,$$
then $H_X H_Z^T = 0 \pmod 2$. Moreover, if the pair partition is **pair-unique** (each unordered column pair $\{u, v\}$ appears at most once in any row $i$ of $P_X$ and at most once in any row $j$ of $P_Z$), then the cocycle equations do not force trivial $4$-cycles in the lifted Tanner graph.

*Proof.* The $(i, j)$ block of $H_X H_Z^T$ over $\mathbb{F}_2[G]$ equals $\sum_{u \in P_X[i] \cap P_Z[j]} M(e_{i,u} - d_{j,u})$. For each paired $\{u, v\}$ in the partition of $P_X[i] \cap P_Z[j]$, the condition $e_{i,u} - d_{j,u} = e_{i,v} - d_{j,v}$ makes $M(e_{i,u} - d_{j,u}) + M(e_{i,v} - d_{j,v}) = 0 \pmod 2$, so every block vanishes identically. $\square$

### 2.2 Symplectic Involution Collapse and Self-Duality

For even $c$, let $\Pi : \{0, \dots, c-1\} \to \{0, \dots, c-1\}$ be the fixed-point-free involution $\Pi(2t) = 2t + 1$, $\Pi(2t+1) = 2t$, and enforce the **symplectic protograph symmetry**
$$P_Z[j, u] := P_X[j, \Pi(u)] \qquad (0 \le j < r,\; 0 \le u < c).$$
Pair up columns of mixed degrees $(d_X(2t), d_X(2t+1)) = (2, 3)$ whenever possible (so every mixed qubit satisfies $\deg_X(q) + \deg_Z(q) = 2 + 3 = 5 \le 6$, and every remaining degree-3 pair satisfies $3 + 3 = 6$). Enforce symmetric pairing $(i, j; u, v) \in \mathcal{P} \iff (j, i; \Pi(u), \Pi(v)) \in \mathcal{P}$ and impose the **symplectic shift ansatz**
$$d_{j, \Pi(u)} := -e_{j, u} \quad \text{in } G.$$

**Proposition 3 (Symplectic Reduction and Automatic Self-Duality).**
Under the symplectic involution ansatz $P_Z = P_X \Pi$ and $d_{j, \Pi(u)} = -e_{j, u}$:
1. Every diagonal self-pair $(i, i; u, \Pi(u))$ satisfies the cocycle equation identically ($e_{i,u} + e_{i,\Pi(u)} = e_{i,\Pi(u)} + e_{i,u}$).
2. Every off-diagonal conjugate pair $(i, j; u, v)$ and $(j, i; \Pi(u), \Pi(v))$ produces the **same** linear equation
   $$e_{i, u} + e_{j, \Pi(u)} - e_{i, v} - e_{j, \Pi(v)} = 0 \quad \text{in } G,$$
   cutting the number of independent lifting constraints in half and substantially increasing the first cohomology dimension $b_1^{\mathrm{symp}} = \dim H^1_{\mathrm{symp}}(\mathcal{K}, \mathbb{Z})$ modulo row and pair-column gauge shifts.
3. The lifted matrices $H_X$ and $H_Z$ are isomorphic via the explicit qubit permutation $\sigma(u, g) = (\Pi(u), -g)$, which maps check row $(i, g)$ of $H_X$ to check row $(i, -g)$ of $H_Z$. Consequently, $\operatorname{rank}_{\mathbb{F}_2}(H_X) = \operatorname{rank}_{\mathbb{F}_2}(H_Z)$ and $d_X = d_Z$ hold automatically.

*Proof.* Under $\sigma(u, g) = (\Pi(u), -g)$, the support of row $(i, g)$ of $H_X$ is $\{(u, g + e_{i,u}) : P_X[i, u] = 1\}$. Applying $\sigma$ yields $\{(\Pi(u), -g - e_{i,u}) : P_X[i, u] = 1\} = \{(v, (-g) + d_{i,v}) : P_Z[i, v] = 1\}$, which is identically the support of row $(i, -g)$ of $H_Z$. $\square$

### 2.3 Acyclic-Forest Degree-2 Hierarchy and the $\Delta = 2$ Expander Ladder

Suppose $P_X \in \{0, 1\}^{r \times c}$ has constant row weight $6$ and column degrees in $\{2, 3\}$, with $\Delta := c - 2r \ge 1$ so the nominal lifted logical dimension is $k = \Delta P$ (rate $R = \Delta / c$). Counting incidences gives $2 n_2 + 3 n_3 = 6r$ and $n_2 + n_3 = c = 2r + \Delta$, hence
$$n_2 = 3 \Delta, \qquad n_3 = 2r - 2\Delta.$$
Every degree-$2$ column of $P_X$ joins two check rows of $P_X$, defining a multigraph $G_2(P_X)$ on $r$ vertices with $n_2 = 3\Delta$ edges. A cycle of length $\ell$ in $G_2(P_X)$ yields a closed check-free path of weight $\ell$ in the base protograph; when lifted, short cycles in $G_2(P_X)$ create low-weight codewords that cap the achievable minimum distance.

Requiring $G_2(P_X)$ to be an **acyclic forest** (zero degree-$2$ cycles) forces
$$n_2 = 3\Delta \le r - 1 \iff r \ge 3\Delta + 1.$$
For $\Delta = 2$ (fixed $n_2 = 6$, nominal rate $R = 2/(2r+2) = 1/(r+1)$):
- At $r = 6$ ($6 \times 14$, $n_2 = 6 = r$), $G_2(P_X)$ has a single unicyclic component whose lifted length is boosted by a factor up to $P = 10$, yielding our **$N = 144$ record $[[140, 20, 10]]$** ($kd^2/n = 100/7$).
- For $r \ge 7$ ($7 \times 16$, $8 \times 18$, $9 \times 20$, $10 \times 22$, ...), $G_2(P_X)$ is strictly **acyclic**, and the fraction of degree-$3$ qubits $n_3 / c = (2r - 4)/(2r + 2) = 1 - 3/(r + 1)$ increases strictly with $r$ toward the $3$-regular expander limit. At $N = 512$, this trade-off increases distance faster than $R^{-1/2}$ across $r = 7, 8, 9, 10$:
  $$d = 16, 17, 18, 19 \implies \frac{d^2}{r + 1} = \frac{256}{8} = 32 < \frac{289}{9} \approx 32.11 < \frac{324}{10} = 32.40 < \frac{361}{11} \approx 32.82.$$
At $N = 288$, the $r = 8$ ($8 \times 18$) acyclic-forest protograph lifted over $\mathbb{Z}_{16}$ achieves $[[288, 32, 14]]$ with $kd^2/n = 196/9 \approx 21.7778$.

For each protograph, exact integer Smith Normal Form (SNF) computes a free $\mathbb{Z}$-basis (and any torsion generators) of the symplectic cocycle kernel modulo gauge shifts. Because the lifting equations are linear over $\mathbb{Z}$, the same integral basis lifts over any finite abelian group $G = \mathbb{Z}_{P_1} \times \dots \times \mathbb{Z}_{P_s}$ (including 2D tori such as $\mathbb{Z}_5 \times \mathbb{Z}_5$, which produced $[[500, 50, 18]]$).

---

## 3. Soundness Proof of the Zero-Symmetry Exact Distance Certifier

While the search phase uses $G$-orbit reduction, **every reported distance $d_X, d_Z$ is certified independently with zero symmetry assumptions** by `certify_distance.cpp` (and cross-checked with `--no-stab-prune` and a pure-Python independent certifier).

Fix a Pauli side with check matrix $H_{\mathrm{chk}} \in \mathbb{F}_2^{m_c \times n}$ and stabilizer matrix $H_{\mathrm{stab}} \in \mathbb{F}_2^{m_s \times n}$ (so $(H_{\mathrm{chk}}, H_{\mathrm{stab}}) = (H_Z, H_X)$ for $d_X$, and $(H_X, H_Z)$ for $d_Z$). Let $\mathcal{L} := \ker(H_{\mathrm{chk}}) \setminus \operatorname{row}(H_{\mathrm{stab}})$ be the set of nontrivial logicals, and $d_{\min} := \min_{v \in \mathcal{L}} \operatorname{wt}(v)$.

**Theorem 4 (100% Completeness and Soundness of `certify_distance.cpp`).**
Given any upper bound $W \ge d_{\min}$, `certify_distance.cpp` returns the exact minimum distance $d_{\min}$ together with a verified logical witness $v^* \in \mathcal{L}$ of weight $d_{\min}$.

*Proof.* We verify each of the five algorithmic components:

1. **Connected-component root partition (lossless):** Let $v \in \mathcal{L}$ have minimum weight $\operatorname{wt}(v) = d_{\min}$. Decompose $\operatorname{supp}(v)$ into connected components $S_1, \dots, S_t$ in the bipartite Tanner graph of $H_{\mathrm{chk}}$ (two qubits in $\operatorname{supp}(v)$ are adjacent if they share a row of $H_{\mathrm{chk}}$). Because no row of $H_{\mathrm{chk}}$ meets two distinct components, every component vector $v^{(a)}$ (with support $S_a$) satisfies $H_{\mathrm{chk}} v^{(a)} = 0 \pmod 2$. If $v^{(a)} \in \operatorname{row}(H_{\mathrm{stab}})$ for all $a$, then $v = \bigoplus_{a=1}^t v^{(a)} \in \operatorname{row}(H_{\mathrm{stab}})$, contradicting $v \in \mathcal{L}$. Thus some component $v^{(a)}$ belongs to $\mathcal{L}$; by minimality of $\operatorname{wt}(v)$, we must have $t = 1$, i.e., **every minimum-weight logical $v \in \mathcal{L}$ induces a connected subgraph of the check Tanner graph**. Let $q_0 = \min \operatorname{supp}(v) \in \{0, \dots, n-1\}$. In root branch $q_0$, we fix $x_q = 0$ for all $q < q_0$ and $x_{q_0} = 1$. At any intermediate partial assignment consistent with $v$, if the currently selected subset $S \subsetneq \operatorname{supp}(v)$ is nonempty, connectivity of $\operatorname{supp}(v)$ implies at least one check in $H_{\mathrm{chk}}$ meets both $S$ and $\operatorname{supp}(v) \setminus S$. If every check meeting $S$ had even overlap with $S$, then $S$ itself would be in $\ker(H_{\mathrm{chk}})$: if $S \in \mathcal{L}$ then $\operatorname{wt}(S) < \operatorname{wt}(v)$ contradicts minimality; if $S \in \operatorname{row}(H_{\mathrm{stab}})$ then $v \oplus S \in \mathcal{L}$ has strictly smaller weight $\operatorname{wt}(v) - \operatorname{wt}(S) < \operatorname{wt}(v)$, again contradicting minimality! Therefore, as long as $S \subsetneq \operatorname{supp}(v)$, there is **always** at least one currently unsatisfied check, and $\operatorname{supp}(v)$ must contain at least one unassigned qubit in every unsatisfied check. Branching exclusively on the unassigned qubits of an unsatisfied check (partitioning into $x_{q_1}=1$; $x_{q_1}=0, x_{q_2}=1$; ...) is therefore 100% lossless.

2. **Two-way forced unit propagation (exact):** For any check row $c$ with current parity $p_c \in \{0, 1\}$ and $r_c$ unassigned qubits: if $r_c = 0$ and $p_c = 1$, no completion can satisfy $H_{\mathrm{chk}} v = 0$; if $r_c = 1$, the unique remaining unassigned qubit $q$ must satisfy $x_q = p_c$ in every valid completion.

3. **Admissible lower bounds (never overestimate):** Let $U$ be the set of currently unsatisfied checks, with $u = |U|$.
   - *Degree-cover bound:* For each unassigned qubit $q$, let $\delta_U(q)$ be the number of checks in $U$ containing $q$. Selecting any $t$ additional unassigned qubits can flip at most the sum of the $t$ largest values of $\delta_U(q)$, so any valid completion requires at least $\mathrm{LB}_{\mathrm{deg}}$ additional qubits where $\mathrm{LB}_{\mathrm{deg}}$ is the minimum $t$ whose top-$t$ degree sum is $\ge u$.
   - *Disjoint-packing bound:* If $U' \subseteq U$ is a subset of unsatisfied checks whose sets of unassigned qubits are pairwise disjoint, then every check in $U'$ requires at least one distinct unassigned qubit set to $1$, so any valid completion requires at least $|U'|$ additional qubits.
   Thus $\max(\mathrm{LB}_{\mathrm{deg}}, |U'|)$ is a 100% admissible lower bound on additional weight, and pruning when $|S| + \mathrm{LB} > w_{\mathrm{limit}}$ never discards a logical of weight $\le w_{\mathrm{limit}}$.

4. **Stabilizer half-weight lemma (optional accelerator; also independently disabled via `--no-stab-prune`):** Suppose $v \in \mathcal{L}$ satisfies $|v \cap s| > |s|/2$ for some stabilizer row $s$ of $H_{\mathrm{stab}}$. Then $v' = v \oplus s \in \mathcal{L}$ (same logical coset) has strictly smaller weight $\operatorname{wt}(v') = \operatorname{wt}(v) + |s| - 2|v \cap s| < \operatorname{wt}(v)$, contradicting minimality of $v$. Hence every minimum-weight logical satisfies $|v \cap s| \le \lfloor |s|/2 \rfloor$ for every stabilizer row $s$; whenever $|S \cap s| = \lfloor |s|/2 \rfloor$, all remaining unassigned qubits of $s$ are forced to $0$. To eliminate any reliance on this lemma, `verify.py` additionally runs `--no-stab-prune` across **all three primary record codes** (`[[140,20,10]]`, `[[288,32,14]]`, `[[506,46,19]]`) and confirms identical exact distances.

5. **Exact nontriviality test and witness re-verification:** Every leaf with $U = \emptyset$ is tested for $v \notin \operatorname{row}(H_{\mathrm{stab}})$ via exact $\mathbb{F}_2$ reduced row echelon form (RREF), and the reported minimum-weight witness is independently checked for $H_{\mathrm{chk}} v^* = 0 \pmod 2$ and $v^* \notin \operatorname{row}(H_{\mathrm{stab}})$. $\square$

---

## 4. Independent Cross-Checks and Planted Negative Controls

In addition to `certify_distance.cpp` (`stab_prune=1`), `verify.py` executes three independent safeguards:
1. **Pure check-graph exhaustion (`--no-stab-prune`):** Runs `certify_distance` with stabilizer half-weight pruning disabled on all three primary record codes ($[[140,20,10]]$, $[[288,32,14]]$, $[[506,46,19]]$), confirming exact agreement $d_X = d_Z = 10, 14, 19$.
2. **Independent pure-Python exact certifier (zero C++, zero stabilizer pruning, trivial bound $\lceil |U| / \max_q \deg_{\mathrm{chk}}(q) \rceil$):** Independently certifies zero nontrivial $X$- or $Z$-logicals of weight $\le 9$ on $[[140, 20, 10]]$ across all $140$ roots using only the Python standard library.
3. **Planted weight-$(d-1)$ negative controls:** For each primary record code $[[n, k, d]]$, we take the certified weight-$d$ $X$-logical witness $w_X$, drop one qubit to obtain $w'$ of weight $d-1$, and delete only the ($\le 3$) rows of $H_Z$ having odd overlap with $w'$. This produces a valid weight-6, degree-6 CSS code ($H_X H_Z'^T = 0 \pmod 2$) with a verified nontrivial $X$-logical $w' \in \ker(H_Z') \setminus \operatorname{row}(H_X)$ of weight $d-1$. Running `certify_distance` immediately detects $d_X \le d-1$ on all three codes (`140 -> 9`, `288 -> 13`, `506 -> 18`).
4. **Proposal `#3719` schema compatibility:** All five JSON files in `codes/` include the exact `n`, `HX`, `HZ`, `d`, and `logical` (`{"type": "X", "support": [...]}`) fields and pass the `PC-90526` proposal verification script (`--check-json`).

---

## 5. References

1. Physics Commons Problem `PC-090526` (Issue `#3719`): *Maximum finite-length rate-distance efficiency $kd^2/n$ of weight-6, degree-6 CSS quantum LDPC codes*, and prior upper-bound submissions `#4678` and `#4911`.
2. S. Bravyi, A. W. Cross, J. M. Gambetta, D. Maslov, P. Rall, and T. J. Yoder, *High-threshold and low-overhead fault-tolerant quantum memory*, Nature **627**, 778-782 (2024), `arXiv:2308.07915`.
3. K. Okada and K. Kasai, *Pair-Partition Constructions for CPM-Based Quantum LDPC Codes*, `arXiv:2607.14091` (2026).
4. G. Lee, *Bicycle Race: small two-block codes on the Pareto frontier*, `arXiv:2610.13880` (2026).
5. QEC Challenge Leaderboard (`https://qecchallenge.com/`), weight-6 degree-6 CSS benchmarks `120-24-8-b`, `252-36-12`, and `512-64-16`.
