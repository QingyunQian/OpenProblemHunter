# Derivation and Verification Log — PC-090296 (All Odd Dimensions)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** Physics Commons `PC-090296` (Issue `#2869`)

---

## 1. Literature Audit and Problem Analysis

- Reviewed the foundational equivalence of Girard et al. (2022, Theorem 19): minimal mixed-unitary rank $r_d = d(d+1)/2$ of $\Phi_d(X) = \frac{\operatorname{Tr}(X) I_d + X^T}{d+1}$ is equivalent to an orthogonal symmetric unitary basis $\mathrm{OSUB}(d)$ of $\mathcal{S}_d$.
- Checked prior partial results verbatim from opened sources:
  - Girard et al. (2022): all even $d \ge 2$ and $d = 3$ (Theorem 23).
  - Levick & Rahaman (2021, Theorem 3.8, Corollary 3.12): primes $d \equiv 7 \pmod 8$ via real equiangular projections (requiring a real Hadamard matrix of order $(d+1)/2$).
  - Ma (15 Nov 2026, `hexagon:2611.00505v1`): chirped circulants certifying all odd $3 \le d \le 67$ via Arb ball arithmetic, plus a prime-$p$ reduction of size $(p+1)/2$ (Proposition 12) and the observation that raw tensor products $\mathrm{OSUB}(a) \otimes \mathrm{OSUB}(b)$ fail for odd $a, b$ because odd skew-symmetric matrices are singular.
  - Zhang & Cui (`#3010`, 18 Dec 2026): Theorem A giving $\mathrm{OSUB}(2m - 1)$ from any real Hadamard $H_m$ and any symmetric or skew Hadamard $S_{2m}$ (covering all $d \equiv 7 \pmod 8 \le 1327$ via Hadamard censuses).
  - Di (`#4157`, 19 Dec 2026): all $d = 3^n$ and sufficiently large odd multiples of $9$ (via a zero-diagonal $A_9$ seed, Lemma 2 giving $\mathrm{OSUB}(a) \implies \mathrm{OSUB}(9a)$ for odd prime powers $a \ge 9$, and Keevash's asymptotic hypergraph design theorem).

## 2. Discovering the Universal Operator Gluing Lemmas (Lemmas A, B, C)

- **Lemma A:** Constructed the $d$-element OSUB of $\mathcal{D}_a \oplus k\,\mathcal{S}(C_4)$ ($a + 4k = d$) using consecutive Fourier frequencies on $2 \times 2$ unitary blocks $W_s(j) = \frac{1}{\sqrt{2}} \begin{pmatrix} \omega^{f_s j} & \omega^{(f_s+1)j} \\ -\omega^{(f_s+2)j} & \omega^{(f_s+3)j} \end{pmatrix}$. This directly converts any $4$-ARCS of $K_{8M+1}$ into $\mathrm{OSUB}(8M+1)$.
- **Lemma B:** Designed the paired $C_6$ decomposition $\mathcal{D}_6 = \mathcal{D}_6^- \oplus \mathcal{D}_6^+$ with $E(C_6) = M_1 \sqcup M_2$. During explicit matrix assembly verification, refined Half 0 using the anticommuting symmetric orthogonal pair $B_1, B_2$ ($B_1 B_2^\dagger = -B_2 B_1^\dagger$) with coefficients $\alpha_r(j) = \frac{1}{2}(\omega^{p_r j} + \omega^{q_r j})$, $\beta_r(j) = \frac{1}{2i}(\omega^{p_r j} - \omega^{q_r j})$, and Half 1 using $(f_0, f_1, f_2) = (0, 1, 3)$ giving distinct frequencies $\{0, 1, 2, 3, 4, 6\}$ modulo every odd $d \ge 7$. Verified directly in $21 \times 21$ and $63 \times 63$ matrix assemblies to $< 10^{-14}$.
- **Lemma C (Universal Degree-4 Bridge):** To cover $d \equiv 3 \pmod 4$ without relying on Hadamard matrices or $9 \mid d$, discovered an exact algebraic $2d$-element OSUB on $\mathcal{S}_3(T) \oplus 2 K_{4,4} \oplus (E_0 \sqcup E_1)$ valid for every $d = 19 + 4r$ ($r = 0$ or $r \ge 2$). Verified both symbolically via the exact 19-frequency cancellation table and numerically via full matrix checks for $d \in \{19, 27, 31, 35, 39\}$.

## 3. Elementary $C_4$-Frames and Combinatorial Base Blocks

- Found 7 exact combinatorial base blocks via targeted algebraic/cyclic search and verified every edge and vertex class exhaustively:
  - $K_{17}$, $\mathbb{Z}_3$-cyclic $K_{25}$, and $\mathbb{Z}_5$-cyclic $K_{41}$ ($4$-ARCS for $1 \pmod 8$);
  - $K_{21}$ ($C_6$-modified $4$-ARCS for $5 \pmod 8$);
  - $\mathrm{HF}_3(12)$, $\mathrm{HF}_3(20)$, and $\mathbb{Z}_3$-cyclic $\mathrm{HF}_3(24)$ (hole-$K_3$ blocks for $3 \pmod 4$).
- Note on cyclic $4$-ARCS search: an initial run placed missed singletons on layers $4..7$ instead of $0..3$, creating a degree obstruction ($best\_rem = 1$ on $K_{25}$); fixing the missed layers to $0..3$ (matching the half-parallel class $H$) immediately yielded exact solutions for $K_{25}$, $\mathrm{HF}_3(24)$, and $K_{41}$.
- Rather than chasing larger unstructured base blocks (which hit hill-climbing plateaus above $\sim 56$ $C_4$'s), proved completely elementary $C_4$-frame theorems (**F1** for $(4a)^u (4b)^1$, odd $u \ge 3$; **F2** for $(4a)^4$ and $(4a)^4 (4b)^1$, $a \le b \le 2a$; **F3–F4** for $8^3 4^1, 8^4 4^1$) using only König's edge-coloring theorem and an exact 4-line 1-factorization of $C_m[2]$ (odd $m \ge 3$).
  - Caught and fixed two subtle early bugs during constructive verification: (i) $M_1 = \mathrm{flip}(M_0)$ in $C_m[2]$ always leaves two odd $m$-cycles, fixed via the non-flip 4-matching construction; (ii) Case 2 ($0 < b < a$, $a$ even) in Theorem F1 required an explicit difference-distinct ordering `x_rem_ord`, verified across 41 frame parameter triples.
- Audited the exact paired-$K_{4,4}$ requirement of Lemma C: proved that 2-blowups of ordinary frames and Wilson's construction on $\mathrm{TD}(4, n)$ ($n \ge 3, n \ne 6$, Bose–Shrikhande–Parker 1960) and affine-plane $\mathrm{TD}(5, q)$ ($q \ge 4$ prime power) with weight $4$ on at most one point of the final group yield **100% paired-$K_{4,4}$** frames ($\ge 4$ disjoint $K_{4,4}$'s in every pair of every group), requiring zero external 3-MOLS existence theorems beyond prime-power affine planes.
- Constructed and verified Theorem F5, a 100% paired-$K_{4,4}$ $C_4$-frame of type $20^8 24^1$ (using Step-2 untouched pairs + $\mathbb{Z}_2$-periodic König multigraph + König 6-coloring of $K_{5,6}$ cyclic diagonals), resolving $d = 187 = 3 + 184$ combinatorially and lowering the $3 \pmod 4$ strong-induction threshold to $K \ge 171$ ($d \ge 687$).

## 4. Resolving All 61 Remaining Finite Dimensions

- **24 remaining $d \equiv 7 \pmod 8$ ($\le 391$):** Verified that 23 of the 24 real Hadamard pairs $(H_m, S_{2m})$ follow directly from Paley I, Paley II, Sylvester/skew doubling, and Kronecker products. For the sole remaining case $d = 367$ ($m = 184, 2m = 368$), found an exact Williamson matrix $W_{92}$ (4 length-23 symmetric circulants via meet-in-the-middle on periodic autocorrelations), giving exact $H_{184} = H_2 \otimes W_{92}$ and Paley I skew $S_{368}$. Verified all 24 pairs in exact integer arithmetic, plus full matrix realizations of Zhang–Cui Theorem A for $d \in \{7, 15, 23\}$.
- **2 exact algebraic cases:** Verified Girard et al. Theorem 23 ($d = 3$) and Di (`#4157`) Lemmas 1–2 ($d = 117 = 9 \cdot 13$) explicitly.
- **35 remaining dimensions (24 odd prime powers + 11 composites):**
  - Generalized Ma's Proposition 12 to all odd prime powers $q = p^r$ over $\mathbb{F}_q$ (handling $9, 27, 125$ alongside all 21 primes $\le 211$ with $N = (q+1)/2 \le 106$).
  - Proved the Burnside square-system identity $N(d, K) = \frac{1}{4|K|}\sum_{k \in K}(\gcd(k-1, d)^2 - 1)$ for every odd-order subgroup $K \le \mathbb{Z}_d^\times$. Solved all 10 squarefree composites with $K = K_{\mathrm{odd}}$ ($N \le 650$) via Levenberg–Marquardt + extended-precision Newton refinement to residual $\le 3.1 \times 10^{-19}$.
  - Diagnosed that the non-squarefree composite $d = 45 = 9 \cdot 5$ had a $3$-nilpotent degeneracy under $K_{\mathrm{odd}} = \{1, 16, 31\}$ (where $16 \equiv 1 \pmod 3$); switched $d = 45$ cleanly to $K = \{1\}$ ($N = 506$), which converged immediately to residual $1.0 \times 10^{-19}$.
  - Proved the global analytic Hessian bound $\|D^2 F(s)[u, w]\|_\infty \le 16 \|u\|_\infty \|w\|_\infty$ in quadrant-optimal Cayley coordinates ($|s_\beta^*| \le \sqrt{2} - 1$).
  - Implemented a zero-dependency pure-Python-3-stdlib $10^{36}$-scaled exact integer interval Banach contraction verifier and certified all 35 roots with safety margins $\ge 4.4 \times 10^{10}\times$ ($L \le 9.61 \times 10^{-11}$, $R \le 6.36 \times 10^{-17}$).

## 5. End-to-End Verification and Negative Controls

- Executed the complete unified `verify_all.py` suite (without `-O`), verifying all 8 sections: operator lemmas, all 7 base blocks, all frame theorems F1–F5, global analytic induction + exhaustive audit of $3 \le d \le 4003$, all 24 exact integer Hadamard pairs, all 35 exact integer Banach contraction certificates, full end-to-end $d \times d$ matrix assembly and exact Werner–Holevo channel verification across $d \in \{3, 5, 7, 9, 13, 15, 17, 21, 23, 25, 27, 33, 35, 63, 75, 87\}$ (including full $63 \times 63$, $75 \times 75$, and $87 \times 87$ paired-$K_{4,4}$ frame + $\mathrm{HF}_3$ matrix assemblies!), and 4 adversarial negative controls. Every check passed cleanly.
