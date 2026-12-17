# Solution Review Report: Physics Commons #2176 (`PC-90147`)

- **Reviewed submission:** [#2176](https://github.com/OpenRSI-Foundation/physics-commons/issues/2176) (`[PC-90147] Solution: Two Pauli stabilizers leave only seven local types, with leakage bounds elsewhere`)
- **Pinned materials:** `https://github.com/DelicateNorman/pc-90147/tree/05738f3c6eea2d1b48f97259fc76fbf3945377ae`
- **Problem statement:** [#1803](https://github.com/OpenRSI-Foundation/physics-commons/issues/1803) (`PC-90147`)
- **Earlier partial submission:** [#2017](https://github.com/OpenRSI-Foundation/physics-commons/issues/2017) (Qian, excluding $\ge 3$ independent Pauli stabilizers and bounding 4-check leakage)
- **Verdict:** **Confirmed correct**

---

## 1. Problem Alignment and Literature Verification

1. **Alignment with `#1803`:** Problem `#1803` asks whether an isometry $V:\mathbb{C}^3 \to (\mathbb{C}^2)^{\otimes 7}$ can compress all weight-1 and weight-2 Paulis to scalars, allowing arbitrary complex amplitudes, degeneracy, and nonadditive encodings. Submission `#2176` explicitly preserves all generality (arbitrary local Pauli axes, degeneracy, and complex amplitudes), makes no unrestricted nonexistence claim, and proves a quantitative restriction on containment in the rank-32 joint eigenspace $\Pi$ of two independent commuting Pauli checks for any choice of eigenvalues.
2. **Novelty relative to `#2017`:** Submission `#2017` excluded containment in rank-16 (3-check) stabilizer subspaces and gave a leakage bound for rank-8 (4-check) subspaces. Submission `#2176` advances to the 2-check (rank-32) regime, ruling out 11 of the 18 high-weight pair types with explicit leakage lower bounds ($\delta \ge 1/218$ in general, $\delta \ge 1/28$ for sitewise-commuting pairs) and isolating 7 unresolved types.
3. **Direct literature checks:**
   - **Anglès Munné & Huber (`arXiv:2603.19901`):** Verified Section 4.2 and Table 1 (`n=7`, `d=3` entry gives `2 - 3`), confirming the rational SDP bound leaves $K \in \{2, 3\}$.
   - **Chuang, Cross, Smith, Smolin & Zeng (`arXiv:0803.3232`):** Verified Corollary 3 ("There does not exist any $((7, 3, 3))$ CWS code...").
   - **Cao et al. (`arXiv:2204.03560`):** Verified Section 5.1 / conclusion discussions explicitly noting that the existence of a $((7, 3, 3))_2$ code is open with numerical VarQEC evidence suggesting nonexistence.
   - **Shor & Laflamme (`quant-ph/9610040`) and Rains (`quant-ph/9611001`):** Verified the quantum MacWilliams and shadow enumerator framework underlying Section 2 and Section 3.

---

## 2. Line-by-Line Audit of `proof.md` / `proof.pdf`

1. **Section 1 (Statement and Setup):**
   - Arbitrary single-qubit unitary rotations preserve the linear span of weight-$\le 2$ Paulis, so choosing common local Pauli axes preserves the Knill–Laflamme scalar compression condition on weights $1$ and $2$.
   - Absorbing the eigenvalue choices $(\pm 1, \pm 1)$ into the two independent commuting checks yields a rank-32 projector $\Pi = \frac{1}{4}(I + \hat{A})(I + \hat{B})$. On the maximally mixed code state $\rho = \frac{1}{3}VV^\dagger$, $\operatorname{Tr}(\rho \Pi) = \frac{1}{3}\operatorname{Tr}(V^\dagger \Pi V) = 1 - \delta$, so $\delta \in [0, 1]$ is the exact disagreement probability.

2. **Section 2 (Physical Preliminaries & Orbit Classification):**
   - Checked the Krawtchouk identity $128 B_i = 3\sum_j K_i^{(7)}(j) A_j$, the spin-flip sign $Y^{\otimes 7} E^{\mathsf{T}} Y^{\otimes 7} = (-1)^{\operatorname{wt}(E)} E$, and Eq. (1): $5 A_1 + A_2 + 3 A_3 - 1 = 10 h_0 + 4 h_1 + 2 h_2 - 4 S_0 - 4 S_1 \le 0$.
   - Checked the $2+5$-site split matrix (lines 78–87), confirming $A_{20} \le 768/896 = 6/7$ and, together with Eq. (1) ($A_1 \le 1/5$, $A_3 \le 1/3$), every non-identity Pauli $E$ of weight $1, 2, 3$ satisfies $|\operatorname{Tr}(PE)/3| \le \sqrt{6/7} < 13/14$. Since $\Pi \le (I+E)/2$, $1 - \delta \le (1 + \sqrt{6/7})/2 < 27/28$, hence $\delta > 1/28$.
   - Checked the $S_7 \ltimes C_3^7$ and $\mathrm{GL}(2,\mathbb{F}_2)$ reduction: $r$ (sitewise anticommutation count) is even by global commutation and invariant under generator basis change, while $\mathrm{GL}(2,\mathbb{F}_2) \cong S_3$ permutes the three equal-axis non-identity types arbitrarily, sorting them as $x \le y \le z$. The three nonzero check products have weights $r+x+y \le r+x+z \le r+y+z$. Exactly 18 canonical tuples $(r,x,y,z,t)$ satisfy $r \in \{0,2,4,6\}$, $r+x+y \ge 4$, and $r+x+y+z+t=7$.

3. **Section 3 (Projecting Without Renormalizing):**
   - Checked that $D^\perp/D$ ($|D^\perp/D| = 1024$) forms an orthogonal basis of $\mathcal{L}(\operatorname{im}\Pi)$ with $\operatorname{Tr}_\Pi(\hat{E}_i\hat{E}_j) = 32\delta_{ij}$.
   - **Eq. (2) ($0 \le b_i - a_i \le 2\delta^2$ for $i \in L$):** Verified strictly. Choosing a representative $E_i$ of weight $\le 2$ (commuting with $\Pi$), $V^\dagger E_i V = \lambda I_3 = M_i + N_i$ with $N_i = V^\dagger(I-\Pi)E_i(I-\Pi)V$. Decomposing $E_i = E_i^+ - E_i^-$ shows $\|N_i\|_1 \le \operatorname{Tr}(V^\dagger(I-\Pi)V) = 3\delta$. By convexity on the $3\times 3$ $\ell_1$-eigenvalue ball $\|\mu\|_1 \le c$, the traceless squared Frobenius norm satisfies $\|N_i - \frac{\operatorname{Tr}N_i}{3}I_3\|_F^2 \le \frac{2}{3} c^2$ (attained at rank-1 $(c,0,0)$), giving $3(b_i - a_i) \le \frac{2}{3}(3\delta)^2 = 6\delta^2$, i.e., $b_i - a_i \le 2\delta^2$. (This also holds for $i=0$.)
   - **Eq. (3) ($32 b_i = 3\sum_j (-1)^{[i,j]} a_j$ and $32 s_i = 3\sum_j (-1)^{[i,j]+q(j)} a_j \ge 0$):** Checked the polarization identity $\operatorname{wt}(a+b) \equiv \operatorname{wt}(a) + \operatorname{wt}(b) + [a,b] \pmod 2$, ensuring existence of $v$ with $q|_D \equiv 0$ and well-definedness of $q$ on $D^\perp/D$. Expanding $Q = CC^\dagger$ and $\hat{E}_{i+v}\widetilde{Q}\hat{E}_{i+v}$ on $(\mathbb{C}^2)^{\otimes 7}$ verifies both identities and nonnegativity $s_i \ge 0$ without requiring $C$ to be isometric.

4. **Section 4 (Small Measurement Blocks):**
   - Checked lifting a commuting subgroup $H \subseteq L$ of size $m$ to an actual abelian Pauli group on $\operatorname{im}\Pi$ via a basis of $H$, character projectors $Q_u$ of rank $32/m$, and Parseval identities in Eq. (4).
   - For $m=16$, $\operatorname{rank}(F_u) \le 2$ forces $\|F_u - p_u I\|_F^2 \ge \frac{3}{2} p_u^2$, yielding $32\delta^2 \ge \frac{1}{2}(1-\delta)^2$, i.e., $\delta \ge 1/9$.
   - For $m=8$, $\|e\|_2 \le 2\delta$ follows from $\|X\|_{\mathrm{op}}^2 \le \frac{2}{3}\|X\|_F^2$ for $3 \times 3$ traceless Hermitian $X$. Eq. (5) ($\|p\|_2 \le \frac{1}{2} + \delta$) follows from $\sum_{h \in H} \alpha_h^2 \le 1 + A_1 + A_2 \le 2$, $|m_h - s_h \alpha_h| \le \delta$, and the triangle inequality in $\mathbb{R}^8$.
   - **Spectral block lemma and Eq. (6):** Checked that $\operatorname{Tr}(Q_u \hat{E}_g) = 0$ for $g \notin H$ commuting with $H$, so $\hat{E}_g$ has spectrum $(+1,+1,-1,-1)$ on $\operatorname{im}(Q_u)$ and $F_u \pm Z_u \ge 0$ have rank $\le 2$. Even when $F_u$ is singular or $p_u < e_u$, unit vectors in $\ker(F_u \mp Z_u)$ certify $|a|,|c| \le e_u$ and $|\beta| \le p_u + e_u$. The exact identity $\operatorname{Tr}(Z_u^2) - (\operatorname{Tr} Z_u)^2 - 2p^2 = 2((p-\beta)a - (p+\beta)c - ac)$ and $|p-\beta|+|p+\beta| = 2\max(p,|\beta|)$ yield $|R_{H,g}| \le 256(4\|p\|_2\|e\|_2 + 6\|e\|_2^2) \le 256(4\delta + 32\delta^2)$.

5. **Section 5 & Section 6 (Integer Certificates and Coverage):**
   - Verified the linear combination $\Sigma(a) \le -M(1-\delta)^2$ against the lower bound $-64 B \delta^2 - 256 T(4\delta + 32\delta^2)$ and monotonicity on $\delta \in [0, 1]$ yielding Eq. (7).
   - Verified that all $r=0$ types with $r+x+y \ge 4$ (all 3 of them) are excluded with $k \le 16 < 28$, and low-weight $r=0$ pairs give $\delta > 1/28$, confirming the $\delta \ge 1/28$ claim. Across all types outside the 7 open ones, the worst denominator is $k=218$ at $(4,0,0,2,1)$, confirming $\delta \ge 1/218$.

---

## 3. Computational Replay & Independent Verification

1. **Verbatim Author Replay (remote Linux compute node, single-threaded BLAS):**
   - `python3 -BIS verify.py`: exit `0` (`2.55s`), `4 subgroup + 7 dual exclusions; 7 unresolved types.`
   - `python3 -BIS independent.py`: exit `0` (`1.79s`), `admissible ordered-digit multisets 60807`, identical dual margins and slacks.
   - `python3 -B controls.py` (with NumPy): exit `0`, `mutations rejected: 27`, `block tests (including ranks 0,1,2,3): 200`, `coset vs block normalizations: 100`.
   - `diff -u check_output.txt` against the concatenated replay output produced **zero differences**.

2. **Independent From-Scratch Verification (`independent_check.py`, `2.74s`, exit `0`):**
   - **Part 1:** Directly verified single-qubit $Y E^{\mathsf{T}} Y = (-1)^{\operatorname{wt}(E)} E$, exact 7-qubit Krawtchouk sums over all $4^7 = 16{,}384$ Paulis, Eq. (1), the $2+5$-site split matrix, and $(1+\sqrt{6/7})/2 < 27/28$.
   - **Part 2:** Exhaustively enumerated all $170{,}544$ ordered-pair multisets ($60{,}807$ admissible), recovered the 18 canonical orbits, and tested $S_7 \ltimes C_3^7$ and $\mathrm{GL}(2,\mathbb{F}_2)$ invariance on 500 random admissible pairs.
   - **Part 3:** Constructed the explicit $128 \times 2$ Steane $[[7,1,3]]_2$ isometry, verified all 210 weight-1 and weight-2 compressions vanish, and confirmed $\delta=0$ for Steane stabilizer pairs of types `(0,2,2,2,1)`, `(4,0,0,0,3)`, and `(2,0,2,2,1)` (which are excluded for $K=3$ with $k=16, 24, 42$, demonstrating sharpness of $K=3$ vs $K=2$). Directly checked Eq. (2) saturation ($b_i - a_i = 2\delta^2$ for rank-1 leakage), Eq. (3) and Eq. (6) in $\mathbb{C}^{128}$, and the $3\times 3$ spectral block lemma across 200 rank 0–3 test cases.
   - **Part 4:** Re-verified all 18 entries in `certificates.json` using pure Python integer arithmetic without reusing author code, confirmed every table entry in Section 6, confirmed that $k-1$ fails Eq. (7) for all 7 duals (tightness), and verified 21 negative controls (including invalidating $K=2$ in the Steane-compatible duals).
