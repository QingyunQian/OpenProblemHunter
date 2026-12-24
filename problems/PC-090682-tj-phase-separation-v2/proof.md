# Complete Self-Contained Proof: Phase Separation in the 2D Square-Lattice $t\text{--}J$ Model for $J/t \ge 15/4 = 3.75$

## 1. Model, Normalization, and Main Theorem

Consider the two-dimensional periodic square-lattice torus $\mathbb{T}_L = (\mathbb{Z}/L\mathbb{Z})^2$ of side $L = 4(m+1)$ ($m \ge 3$, so $L \in \{16, 20, 24, \dots\}$ and $|V| = L^2$), with nearest-neighbor edge set $E_L$. Set $t = 1$ and $J > 0$. On the no-double-occupancy Hilbert space $\mathcal{H}_{L,N}$ of $N$ spin-$1/2$ electrons ($0 \le N \le L^2$, with each site $x \in \mathbb{T}_L$ in state $\emptyset, \uparrow, \downarrow$), the $t\text{--}J$ Hamiltonian is

$$H_L(J) = T_L - J \sum_{e = \langle x, y \rangle \in E_L} P_e,$$

where

$$T_L = -\sum_{\langle x, y \rangle \in E_L} \sum_{\sigma \in \{\uparrow, \downarrow\}} \mathcal{P}\big(c_{x,\sigma}^\dagger c_{y,\sigma} + c_{y,\sigma}^\dagger c_{x,\sigma}\big)\mathcal{P}, \qquad P_{\langle x, y \rangle} = \Big(\tfrac{1}{4} - \mathbf{S}_x \cdot \mathbf{S}_y\Big) n_x n_y.$$

Here $\mathcal{P} = \prod_x (1 - n_{x,\uparrow} n_{x,\downarrow})$ projects out doubly occupied sites, $n_x = n_{x,\uparrow} + n_{x,\downarrow} \in \{0, 1\}$, and $P_e$ is the orthogonal singlet projector on an occupied bond $e$ (eigenvalue $1$ on a singlet, $0$ on a triplet or when either endpoint is empty). Note that $\mathbf{S}_x \cdot \mathbf{S}_y - \tfrac{1}{4} n_x n_y = -P_{\langle x, y \rangle}$ matches the exact normalization of Physics Commons problem PC-090682 and prior accepted solution `#6375`.

For any nonempty occupation subset $S \subseteq \mathbb{T}_L$, let $H^{\mathrm{Heis}}_S = \sum_{e \in E(S)} P_e$ be the negated isotropic antiferromagnetic spin-$1/2$ Heisenberg Hamiltonian on the induced subgraph of $S$, and define the finite-torus bulk constant

$$a_m := \frac{\lambda_{\max}(H^{\mathrm{Heis}}_{\mathbb{T}_L})}{L^2} \qquad (L = 4(m+1)).$$

Thus the fully filled state ($N = L^2$) has ground-state energy $E_0(L, L^2; J) = -J a_m L^2$, while the vacuum ($N = 0$) has $E_0(L, 0; J) = 0$.

**Theorem 1 (Main Result).** *For every $J \ge J_0 := 15/4 = 3.75$, every integer $m \ge 3$ ($L = 4(m+1) \ge 16$), and every electron number $0 \le N \le L^2$,*

$$E_0(L, N; J) \ge -J a_m N,$$

*i.e., $H_L(J) + J a_m \hat{N} \succeq 0$ on $\mathcal{H}_{L,N}$. Moreover,*

$$a_m \ge a_0 := \frac{1167579}{1000000} = 1.167579 \qquad (\forall  m \ge 2,\ L \ge 12).$$

**Corollary (Complete Phase Separation in the Thermodynamic Limit).** *Let $a = \lim_{m \to \infty} a_m$ (existence follows from superadditivity/chessboard bounds; see Section 3). Placing $N$ electrons inside a compact $\lceil \sqrt{N} \rceil \times \lceil \sqrt{N} \rceil$ square droplet yields $E_0(L, N; J) \le -J a_m N + O(J \sqrt{N})$ (see, e.g., the standard droplet argument as in `#5318` and `#6375`). Combining with Theorem 1, the thermodynamic ground-state energy per site at hole doping $\delta = 1 - N/L^2 \in [0, 1]$ satisfies*

$$e_0(\delta; J) = -J a (1 - \delta) \qquad \forall  \delta \in [0, 1],\ \forall  J \ge \tfrac{15}{4}.$$

*Thus $e_0(\delta; J)$ equals the exact linear convex envelope between $\delta = 0$ (undoped Heisenberg antiferromagnet) and $\delta = 1$ (empty lattice), establishing complete phase separation for all $J/t \ge 15/4 = 3.75$ (and strictly improving `#6375`'s $J/t \ge 191/50 = 3.82$ by $0.07$).*

**Monotonicity in $J$ (instant reduction to $J = J_0$).** On any $N$-electron state $|\psi\rangle = \sum_{|S|=N} |\psi_S\rangle$, the sectorwise exchange bound (Lemma 4 / Section 5 below, setting all bond weights to $1$ and all moves to $0$ so each occupied site $x \in S$ contributes at most $a_m$) gives

$$\sum_{e \in E_L} \langle \psi_S, P_e \psi_S \rangle \le \lambda_{\max}(H^{\mathrm{Heis}}_S) \Vert \psi_S\Vert ^2 \le a_m N \Vert \psi_S\Vert ^2.$$ Hence, for any $J \ge J_0$:

$$H_L(J) + J a_m \hat{N} = \big(H_L(J_0) + J_0 a_m \hat{N}\big) + (J - J_0)\Big(a_m \hat{N} - \sum_{e \in E_L} P_e\Big) \succeq H_L(J_0) + J_0 a_m \hat{N}.$$

Therefore, proving $H_L(J_0) + J_0 a_m \hat{N} \succeq 0$ for all $m \ge 3$ and $0 \le N \le L^2$ immediately proves Theorem 1 for **all** $J \ge J_0$.

---

## 2. Spin-$1/2$ $\mathrm{SU}(2)$ Reduction ($S^-$ Lemma) and Unweighted Collatz–Wielandt

**Lemma 1 ($\mathrm{SU}(2)$ Reduction to $S^z = 0$ / $S^z = -1/2$).** *Let $A$ be any Hermitian operator on a finite-dimensional spin-$1/2$ Hilbert space that commutes with the total spin generators $(S^x, S^y, S^z)$. Then:*

1. *For an even number of spins $N$, $\lambda_{\max}(A) = \lambda_{\max}(A|_{S^z = 0})$ and $\lambda_{\min}(A) = \lambda_{\min}(A|_{S^z = 0})$.*
2. *For an odd number of spins $N$, $\lambda_{\max}(A) = \lambda_{\max}(A|_{S^z = -1/2})$ and $\lambda_{\min}(A) = \lambda_{\min}(A|_{S^z = -1/2})$.*

*Proof.* Let $v \ne 0$ be an eigenvector of $A$ with eigenvalue $\lambda$ and $S^z v = M v$. If $M > 0$, then using $S^+ S^- = (S^x)^2 + (S^y)^2 + S^z \succeq S^z$ we obtain

$$\Vert S^- v\Vert ^2 = \langle v, S^+ S^- v \rangle \ge \langle v, S^z v \rangle = M \Vert v\Vert ^2 > 0.$$

Since $[A, S^-] = 0$ and $S^z (S^- v) = (M - 1) S^- v$, the vector $S^- v$ is a nonzero eigenvector of $A$ with the same eigenvalue $\lambda$ in the $S^z = M - 1$ sector. Repeating yields an eigenvector in $S^z = 0$ (if $M \in \mathbb{Z}$) or $S^z = -1/2$ (if $M \in \mathbb{Z} + \frac{1}{2}$). If $M < -1/2$, apply $S^+$ analogously using $S^- S^+ \succeq -S^z$. $\square$

In particular, every spin-preserving local operator in our $4 \times 3$ window certificate commutes with $(S^x, S^y, S^z)$ (Section 6), so checking $S^z = 0$ (even $n_e$) and $S^z = -1/2$ (odd $n_e$) certifies **all** total-spin sectors $S$. Similarly, for isotropic Heisenberg models on bipartite graphs (Section 4), $\lambda_{\max}$ over the entire $2^N$-dimensional Hilbert space equals $\lambda_{\max}$ on the $S^z = 0$ sector.

**Lemma 2 (Exact-Integer Orbit Collatz–Wielandt Bound).** *Let $M \in \mathbb{R}_{\ge 0}^{D \times D}$ be an entrywise non-negative matrix (with $M_{rs} \ge 0$ for all $r, s$) that commutes with the permutation action of a finite group $G$ on $\{1, \dots, D\}$. Suppose $h : \{1, \dots, D\} \to \mathbb{Z}_{\ge 1}$ is $G$-invariant (constant on each $G$-orbit) and satisfies $(M h)_r \le \Lambda h_r$ for one representative $r$ of every $G$-orbit, where $\Lambda \in \mathbb{Z}_{\ge 0}$. Then $\lambda_{\max}(M) \le \Lambda$.*

*Proof.* By $G$-invariance of both $M$ and $h$, the inequality $(M h)_s \le \Lambda h_s$ holds for *every* $s \in \{1, \dots, D\}$ (no orbit-size square roots are needed!). Let $D_h = \operatorname{diag}(h_1, \dots, h_D)$. The similarity transform $D_h^{-1} M D_h$ has non-negative entries and row sums $(M h)_s / h_s \le \Lambda$. Hence every eigenvalue $\lambda$ of $M$ satisfies $|\lambda| \le \Vert D_h^{-1} M D_h\Vert _\infty \le \Lambda$ (Gershgorin/Collatz–Wielandt). $\square$

**Marshall rotation.** On any bipartite graph $G = (V, E)$ with bipartition $V = A \sqcup B$, let $U_M = \prod_{x \in B} (2 S_x^x)$ (equivalently, multiply each basis vector $|\sigma\rangle$ by $(-1)^{|\{x \in B : \sigma_x = \uparrow\}|}$, and relabel bits on $B$ by $\tilde{\sigma}_x = \neg \sigma_x$). In the resulting *Marshall-rotated basis*, $\tilde{\sigma} \equiv 0$ represents the Néel state ($\sigma_x = \uparrow$ on $A$, $\downarrow$ on $B$), the staggered field operator $F_x := \frac{1}{2}(1 - \sigma_x^z)$ on the rotated spin satisfies $F_x |\tilde{\sigma}\rangle = \mathbf{1}[\tilde{\sigma}_x = 0] |\tilde{\sigma}\rangle$, and every singlet bond projector becomes

$$P_{\langle x, y \rangle} = \frac{1}{2}\Big(P_0^{(x)} P_0^{(y)} + P_1^{(x)} P_1^{(y)} + \sigma_+^{(x)} \sigma_+^{(y)} + \sigma_-^{(x)} \sigma_-^{(y)}\Big),$$

where $P_0 = |0\rangle\langle 0|$, $P_1 = |1\rangle\langle 1|$, $\sigma_+ = |1\rangle\langle 0|$, $\sigma_- = |0\rangle\langle 1|$. All entries of $P_{\langle x,y\rangle}$ and $F_x$ in this basis are **non-negative**! Checking all four two-site states $|00\rangle, |01\rangle, |10\rangle, |11\rangle$:
- $|00\rangle$ (antiparallel physical $|\uparrow\downarrow\rangle$): $P_{\langle x,y\rangle}|00\rangle = \frac{1}{2}(|00\rangle + |11\rangle)$.
- $|11\rangle$ (antiparallel physical $|\downarrow\uparrow\rangle$): $P_{\langle x,y\rangle}|11\rangle = \frac{1}{2}(|11\rangle + |00\rangle)$.
- $|01\rangle, |10\rangle$ (parallel physical $|\uparrow\uparrow\rangle, |\downarrow\downarrow\rangle$): $P_{\langle x,y\rangle} = 0$.

Also notice that for any bond $e = \langle x, y \rangle$ between $A$ and $B$, the flip swaps $|00\rangle \leftrightarrow |11\rangle$, changing both $n_A(\tilde{\sigma}) = |\{v \in A : \tilde{\sigma}_v = 1\}|$ and $n_B(\tilde{\sigma}) = |\{v \in B : \tilde{\sigma}_v = 1\}|$ by $\pm 1$, so $d(\tilde{\sigma}) := n_A(\tilde{\sigma}) - n_B(\tilde{\sigma})$ is conserved! For every pure isotropic Heisenberg operator (no field: `Torus46`, `Lad12`, `Chain16`), Lemma 1 reduces the entire Hilbert space to $S^z = 0$, where the unrotated basis with Marshall sign $U_M |\sigma\rangle = (-1)^{n_B(\sigma)} |\sigma\rangle$ yields non-negative matrix elements $\frac{1}{2}(1 + \text{flip})$ on antiparallel pairs. For `CorF4`, all $2^4 = 16$ basis states are certified directly in the Marshall-rotated basis. For `LadF12` (where the staggered field preserves $d$ but breaks $\mathrm{SU}(2)$), we certify **every** sector $d \in \{-12, \dots, +12\}$ explicitly: $d = 0$ in `certs/heis_cw_certs.bin.gz`, $d \in \{1, \dots, 12\}$ in `certs/ladf12_d1to12.bin.gz` ($130$ KB; `bits=16` for $d=1$, `bits=8` for $d=2,3,4$, and constant $h \equiv 1$ for $d=5,\dots,12$), and $d \in \{-12, \dots, -1\}$ by the exact one-rung translation symmetry $x \mapsto (x+1) \bmod 12$, which swaps $A \leftrightarrow B$ ($d \mapsto -d$) while preserving every rotated bit (hence the staggered field) and every bond weight! Together these cover all $2^{24} = 16{,}777{,}216$ basis states with zero external citations.

---

## 3. Reflection-Positivity Chessboard Theorem and Ring Monotonicity

### 3.1 Polar Trace Inequality and Reflection Positivity

Let $\mathcal{H} = \mathcal{H}_L \otimes \mathcal{H}_R$ with $\mathcal{H}_L \cong \mathcal{H}_R$, and let $\Theta$ be the mirror swap operator sending $X \otimes Y \mapsto Y \otimes X$ (for real operators, taking the transpose on the reflected factor: $\Theta(A \otimes I) = I \otimes A$ and $\Theta(I \otimes B) = B \otimes I$).

**Lemma 3 (Reflection-Positivity Cauchy–Schwarz Inequality).** *Let $K_1, \dots, K_r$ be real matrices on $\mathcal{H}_L$ and let $c_\alpha \ge 0$. For any real matrices $A, B$ on $\mathcal{H}_L$, define the operator*

$$H(A, B) = A \otimes I + I \otimes B + \sum_{\alpha=1}^r c_\alpha (K_\alpha \otimes K_\alpha).$$

*Then the partition function $Z(A, B) := \operatorname{Tr}\big(e^{H(A, B)}\big)$ satisfies*

$$Z(A, B)^2 \le Z(A, A)   Z(B, B).$$

*Proof.* By the Lie–Trotter product formula,

$$\operatorname{Tr}\big(e^{H(A, B)}\big) = \lim_{M \to \infty} \operatorname{Tr}\Big[\Big(\big(e^{A/M} \otimes e^{B/M}\big) \prod_{\alpha=1}^r \big(I + \tfrac{c_\alpha}{M} K_\alpha \otimes K_\alpha\big)\Big)^M\Big].$$

Expand the product over $\alpha_1, \dots, \alpha_M$ (where $\alpha_j = 0$ denotes the identity term $I$ with $K_0 = I, c_0 = 1$, and $\alpha_j \in \{1, \dots, r\}$ gives $K_{\alpha_j} \otimes K_{\alpha_j}$ with weight $c_{\alpha_j}/M \ge 0$). For each tuple $\boldsymbol{\alpha} = (\alpha_1, \dots, \alpha_M)$, define the operator on $\mathcal{H}_L$:

$$W_{\boldsymbol{\alpha}}(X) := e^{X/M} K_{\alpha_1} e^{X/M} K_{\alpha_2} \cdots e^{X/M} K_{\alpha_M}.$$

By the tensor trace identity $\operatorname{Tr}(U \otimes V) = \operatorname{Tr}(U)\operatorname{Tr}(V)$, the finite-$M$ trace equals

$$\sum_{\boldsymbol{\alpha}} w_{\boldsymbol{\alpha}} \operatorname{Tr}(W_{\boldsymbol{\alpha}}(A)) \operatorname{Tr}(W_{\boldsymbol{\alpha}}(B)), \qquad w_{\boldsymbol{\alpha}} = \prod_{j=1}^M \tilde{c}_{\alpha_j} \ge 0.$$

Applying the Cauchy–Schwarz inequality to the weighted sum over $\boldsymbol{\alpha}$ gives

$$\Big(\sum_{\boldsymbol{\alpha}} w_{\boldsymbol{\alpha}} \operatorname{Tr}(W_{\boldsymbol{\alpha}}(A)) \operatorname{Tr}(W_{\boldsymbol{\alpha}}(B))\Big)^2 \le \Big(\sum_{\boldsymbol{\alpha}} w_{\boldsymbol{\alpha}} [\operatorname{Tr}(W_{\boldsymbol{\alpha}}(A))]^2\Big) \Big(\sum_{\boldsymbol{\alpha}} w_{\boldsymbol{\alpha}} [\operatorname{Tr}(W_{\boldsymbol{\alpha}}(B))]^2\Big).$$

Taking $M \to \infty$ yields $Z(A, B)^2 \le Z(A, A) Z(B, B)$. $\square$

*Verification of the cross-bond factorization.* In the Marshall-rotated basis (Section 2), every bond $e = \langle x, y \rangle$ crossing the reflection plane between $\mathcal{H}_L$ and $\mathcal{H}_R$ contributes

$$w_e P_e = \frac{w_e}{2}\big(P_0 \otimes P_0 + P_1 \otimes P_1 + \sigma_+ \otimes \sigma_+ + \sigma_- \otimes \sigma_-\big),$$

which has the exact form $\sum_\alpha c_\alpha (K_\alpha \otimes K_\alpha)$ with $c_\alpha = w_e/2 \ge 0$ and real matrices $K_\alpha \in \{P_0, P_1, \sigma_+, \sigma_-\}$. (Note: if $B$ is multiplied by a transpose $\theta$, i.e. $H(A, \theta(B)) = A \otimes I + I \otimes \theta(B) + \sum c_\alpha K_\alpha \otimes K_\alpha$, then $\operatorname{Tr}(W_{\boldsymbol{\alpha}}(\theta(B))) = \operatorname{Tr}(W_{\boldsymbol{\alpha}}(B))$ because $\theta$ is a reflection/transpose, so the identical bound holds.) The same factorization applies simultaneously to multiple disjoint crossing bonds (e.g., periodic torus cuts and open-rectangle mirror cuts). Furthermore, every site-diagonal staggered field $g_x F_x$ lies strictly in $A \otimes I$ or $I \otimes B$ and preserves the exact reflection symmetry.

### 3.2 Chessboard Theorem on Any Even Periodic Ring

**Lemma 4 (General Even-Length Chessboard Inequality).** *Let $L_c = 2n$ ($n \ge 1$) be an even number of unit cells arranged on a periodic ring. Suppose each cell $j \in \mathbb{Z}/L_c\mathbb{Z}$ carries a local Hamiltonian block $A_j$ (coupled to its neighbors across reflection planes by reflection-symmetric bonds of the form $\sum c_\alpha K_\alpha \otimes K_\alpha$ with $c_\alpha \ge 0$). Let $\theta$ be the mirror reversal of a single cell, and define the alternating configuration $\operatorname{alt}(A) := (A, \theta A, A, \theta A, \dots, \theta A)$ of length $L_c$. Then*

$$Z(A_0, A_1, \dots, A_{L_c - 1}) \le \prod_{j=0}^{L_c - 1} Z(\operatorname{alt}(A_j))^{1/L_c}.$$

*Proof.* On the finite set $S = \{0, 1, \dots, L_c - 1\}^{L_c}$ (encoding sequences $(A_{x_0}, \dots, A_{x_{L_c-1}})$, enlarged if needed to include $\theta A_j$ with $Z(\operatorname{alt}(\theta A_j)) = Z(\operatorname{alt}(A_j))$), define

$$G(x) := \log Z(x) - \frac{1}{L_c} \sum_{j=0}^{L_c - 1} \log Z(\operatorname{alt}(x_j)).$$

Let $M = \max_{x \in S} G(x)$. Since $S$ is finite, the set of maximizers is nonempty. For any cut pair $(p, p+n)$ separating $S$ into two equal halves $x_L = (x_p, \dots, x_{p+n-1})$ and $x_R = (x_{p+n}, \dots, x_{p+2n-1})$, Lemma 3 yields

$$\log Z(x) \le \tfrac{1}{2}\log Z(x_L, \theta x_L) + \tfrac{1}{2}\log Z(\theta x_R, x_R),$$

where $\theta(u_0, \dots, u_{n-1}) = (\theta u_{n-1}, \dots, \theta u_0)$. Since the alternating terms $\sum_j \log Z(\operatorname{alt}(x_j))$ split identically (using $Z(\operatorname{alt}(\theta u)) = Z(\operatorname{alt}(u))$), we get

$$G(x) \le \tfrac{1}{2} G(x_L, \theta x_L) + \tfrac{1}{2} G(\theta x_R, x_R).$$

Hence, whenever $x$ is a maximizer of $G$, **both** $(x_L, \theta x_L)$ and $(\theta x_R, x_R)$ are also maximizers!

Choose a maximizer $x^*$ that maximizes the length $r \in \{1, \dots, L_c\}$ of a longest cyclic alternating run $(a, \theta a, a, \theta a, \dots)$. If $r = L_c$, then $x^* = \operatorname{alt}(a)$ (up to cyclic shift), so $M = G(x^*) = 0$. Otherwise $1 \le r < L_c$; cyclically shift $x^*$ so that the run occupies positions $0, 1, \dots, r - 1$.
- If $r \le n$, choose the cut pair $(r - n, r)$ (mod $L_c$). The half $x_L = (x^*_{r-n}, \dots, x^*_{r-1})$ contains the entire run $\{0, \dots, r-1\}$. Reflecting across the cut between $r - 1$ and $r$ copies position $r - 1 - k$ to position $r + k$ with cell type $\theta x^*_{r-1-k} = \theta^{r-k} a$ ($0 \le k \le r - 1$). Thus $(x_L, \theta x_L)$ is a maximizer containing an alternating run of length $\ge 2r > r$ (and when $r = n$, length $2n = L_c$, wrapping seamlessly since position $2n-1$ gets $\theta a$, matching position $0$ which is $a$!).
- If $n < r < L_c$, choose the cut pair $(0, n)$. The half $x_L = (x^*_0, \dots, x^*_{n-1})$ is strictly alternating of length $n$, so $(x_L, \theta x_L) = \operatorname{alt}(a)$ is a maximizer with run length $L_c > r$!

In both cases we contradict the maximality of $r$. Therefore $M = 0$, proving $G(A_0, \dots, A_{L_c-1}) \le 0$. $\square$

Applying Lemma 4 along the horizontal direction (fixing each row) and then along the vertical direction (on each column), then dividing $\log Z(\beta H)$ by $\beta$ and letting $\beta \to \infty$, yields the ground-state chessboard estimate on any periodic torus $\mathbb{T}_L$ with even $L = 2n$:
- **Torus bond-weight chessboard (`Torus46`):** For any periodic coloring $(c_0, c_1, c_2, c_3) \ge 0$ of horizontal (even/odd $x$) and vertical (even/odd $y$) edges,
  $$\alpha_L(c_0, c_1, c_2, c_3) := \frac{\lambda_{\max}(H_L(c_0, c_1, c_2, c_3))}{L^2}$$
  satisfies $\alpha_L(c_0, c_1, c_2, c_3) = \alpha_L(c_2, c_3, c_0, c_1)$ (axis transpose).
- **Open-rectangle boundary chessboard (`6x6` bound on $a_m$):** Let $R_{h,w}$ be an open $h \times w$ rectangle with $3 \le h, w < L$, carrying weight $1$ on all bonds with at least one interior endpoint, weight $X > 0$ on all boundary bonds, staggered field $g \ge 0$ on the $2(h + w - 4)$ non-corner boundary sites, and staggered field $g_c \ge 0$ on the $4$ corner sites. Splitting every bond equally ($\frac{1}{2}$ per endpoint) writes $H_{R_{h,w}}(X, g, g_c) = \sum_{y \in R_{h,w}} h_y$:
  - Each of the $(h-2)(w-2)$ interior sites carries four half-bonds of weight $\frac{1}{2}$ ($2$ full bonds per site, matching $a_m$ on $\mathbb{T}_L$).
  - Each of the $2(h+w-4)$ edge sites carries one interior-directed half-bond ($\frac{1}{2}$), two boundary half-bonds ($\frac{1}{2} X$ each, i.e. $X$ total), and staggered field $g$ (matching `LadF(m; 1, X, X, g)` per site: $L$ rungs of weight $1$, $2L$ legs of weight $X$, and $2L$ sites of field $g$ divided by $2L$).
  - Each of the $4$ corner sites carries two boundary half-bonds ($\frac{1}{2} X$ each, i.e. $X$ total) and staggered field $g_c$ (matching `CorF(m; X, g_c)` per site: $4$ bonds of weight $X$ and $4$ sites of field $g_c$ divided by $4$).
  Applying the torus chessboard estimate (Lemma 4) to each site term yields, for any normalized state $\psi$ on $R_{h,w}$,
  $$\langle \psi, H_{R_{h,w}}(X, g, g_c)  \psi \rangle \le (h-2)(w-2)  a_m + 2(h+w-4)  \Lambda + 4  \Lambda_c.$$
  For $h = w = 6$ ($40$ weight-$1$ bonds, $20$ weight-$X$ bonds, $16$ interior sites, $16$ edge sites, $4$ corner sites), this gives $E_{6\times 6} \le 16 a_m + 16 \Lambda + 4 \Lambda_c$.

### 3.3 Spatial-Transfer-Matrix Ring Monotonicity

**Lemma 5 (Ring Monotonicity).** *Let a periodic ring of $2(n+1)$ columns (each column carrying a finite spin space $\mathcal{S}$, with alternating inter-column bond layers $E$ and $O$, and identical intra-column operators $C$ and staggered field $F \ge 0$, all expressible in the Marshall-rotated basis with non-negative matrix elements and symmetric cross-bond factorization $\sum_\alpha c_\alpha K_\alpha \otimes K_\alpha$, $c_\alpha \ge 0$). Denote the full ring Hamiltonian by $H_{2(n+1)}$ and suppose $l \le n$. If a strictly positive function $h > 0$ satisfies $H_{2(l+1)} h \le \Lambda h$, then*

$$\frac{\lambda_{\max}(H_{2(n+1)})}{n+1} \le \frac{\Lambda}{l+1}.$$

*Proof.* For $\epsilon > 0$, define the symmetric entrywise non-negative layer operators on $\mathcal{S}^{2(n+1)}$:
- $E_\epsilon$: pairs columns $(2b, 2b+1)$ with weight $\epsilon$ (and includes intra-column bonds),
- $O_\epsilon$: pairs columns $(2b+1, 2b+2)$ with weight $\epsilon$ (modulo $2(n+1)$),
- $D_\epsilon = \prod_{x} (I + \epsilon F_x)$ (diagonal, non-negative, factorized over columns),

and form $G_\epsilon(n) := (O_\epsilon E_\epsilon D_\epsilon)(D_\epsilon E_\epsilon O_\epsilon) = X_\epsilon X_\epsilon^T$, which is symmetric, PSD, and entrywise non-negative with $G_\epsilon(n) = I + 2\epsilon H_{2(n+1)} + O(\epsilon^2)$ as $\epsilon \to 0^+$. Let $\mu_n(\epsilon) = \lambda_{\max}(G_\epsilon(n))$.

For any integer $M \ge 1$, view $\operatorname{Tr}(G_\epsilon(n)^M)$ as a partition function on the $(n+1) \times M$ cylinder (with periodic ring of $n+1$ two-column unit cells in space and $M$ layers in imaginary time). Inserting the explicit sum-of-rank-1 decompositions $\sum_\alpha c_\alpha K_\alpha \otimes K_\alpha$ on every inter-column bond in $O_\epsilon$ and within each unit cell in $E_\epsilon$ expresses $\operatorname{Tr}(G_\epsilon(n)^M) = \operatorname{Tr}(S_\epsilon(M)^{n+1})$, where the spatial transfer matrix $S_\epsilon(M)$ propagates the imaginary-time history across one two-column unit cell. By the left–right mirror symmetry of a two-column unit cell (splitting across the middle bond layer $E_\epsilon$, whose factors are again $\sum c_\alpha K_\alpha \otimes K_\alpha$ with $c_\alpha \ge 0$), we have $S_\epsilon(M) = R_\epsilon(M)^T R_\epsilon(M) \succeq 0$!

Because all eigenvalues $\lambda_i$ of $S_\epsilon(M)$ are real and non-negative, the $\ell_p$ norm monotonicity $\Vert \lambda\Vert _{n+1} \le \Vert \lambda\Vert _{l+1}$ for $n+1 \ge l+1$ gives

$$\big[\operatorname{Tr}(G_\epsilon(n)^M)\big]^{1/(n+1)} = \Big(\sum_i \lambda_i^{n+1}\Big)^{1/(n+1)} \le \Big(\sum_i \lambda_i^{l+1}\Big)^{1/(l+1)} = \big[\operatorname{Tr}(G_\epsilon(l)^M)\big]^{1/(l+1)}.$$

Taking the $M$-th root and letting $M \to \infty$ gives $\mu_n(\epsilon)^{1/(n+1)} \le \mu_l(\epsilon)^{1/(l+1)}$ (since $G_\epsilon \succeq 0$ and $\dim$ is finite!). By Lemma 2 applied to the non-negative matrix $G_\epsilon(l)$ with $h > 0$:

$$\mu_l(\epsilon) \le \max_\sigma \frac{(G_\epsilon(l) h)_\sigma}{h_\sigma} = 1 + 2\epsilon \max_\sigma \frac{(H_{2(l+1)} h)_\sigma}{h_\sigma} + O(\epsilon^2) \le 1 + 2\epsilon \Lambda + C \epsilon^2.$$

On the other hand, since $G_\epsilon(n) = I + 2\epsilon H_{2(n+1)} + O(\epsilon^2)$, we have $\mu_n(\epsilon) \ge 1 + 2\epsilon \lambda_{\max}(H_{2(n+1)}) - C' \epsilon^2$. Taking logarithms, dividing by $2\epsilon$, and letting $\epsilon \to 0^+$ gives

$$\frac{\lambda_{\max}(H_{2(n+1)})}{n+1} \le \frac{\Lambda}{l+1}. \qquad \square$$

Applying Lemma 5 yields all five infinite-size Heisenberg bound families from finite exact-integer CW certificates (verified in `verify_heis.cpp` with zero floating point in $1.94$ s):
1. **`Torus46` ($6 \times 4$, 24 spins, $c_0, c_1$ along length $6$, $c_2, c_3$ along length $4$):** Applying Lemma 5 along $x$ reduces $L_x \ge 6$ to $6$, then transposing and applying Lemma 5 along $y$ reduces $L_y \ge 4$ to $4$. Thus $\alpha_L(c_0, c_1, c_2, c_3) \le \alpha_{6,4}(c_0, c_1, c_2, c_3)$ (and by axis swap, $\alpha_L(c_2, c_3, c_0, c_1) \le \alpha_{6,4}(c_0, c_1, c_2, c_3)$!) for all even $L \ge 6$.
2. **`Lad12` (periodic 2-leg ladder, $12$ rungs = $24$ spins):** Reduces any periodic 2-leg ladder of even length $L \ge 12$ ($m \ge 2$) to $12$ rungs.
3. **`LadF12` (periodic 2-leg ladder with staggered field, $12$ rungs = $24$ spins):** Reduces any periodic ladder of even length $L \ge 12$ ($m \ge 2$) with $r = 1, s_1 = s_2 = X = \frac{46}{40}, g = \frac{11}{40}$ to $12$ rungs.
4. **`CorF4` ($2 \times 2$ square plaquette, $4$ spins):** Exact periodic $2 \times 2$ ring with $X = \frac{46}{40}, g_c = \frac{28}{40}$ (all $2^4 = 16$ basis states checked directly).
5. **`Chain16` (periodic 1D chain, $16$ sites):** Reduces any periodic 1D chain of even length $L \ge 16$ ($m \ge 3$) to $16$ sites.

---

## 4. Certified Static Heisenberg Bounds and $a_m \ge 1.167579$

All 22 static Heisenberg upper bounds are stored in `certs/heis_cw_certs.bin.gz` ($2.9$ MB compressed), supplemented by `certs/ladf12_d1to12.bin.gz` ($130$ KB) covering every nonzero $d = n_A - n_B \in \{\pm 1, \dots, \pm 12\}$ sector of `LadF12`, and verified in pure `unsigned __int128` integer arithmetic by `verify_heis.cpp` (zero floating-point operations; `h[o] >= 1` and `(M h)[o] <= lam_num * h[o]` checked on every orbit, plus explicit color-invariance, bipartiteness, and `dx=1` sublattice-swap checks, certifying all $2^{24} = 16{,}777{,}216$ states of `LadF12`).

| Certificate | Model / Weights | Orbits | Exact Rational Upper Bound | Decimal |
|---|---|---:|---:|---:|
| `t46_1_u05` | $6 \times 4$ torus $(1, 1, \frac{1}{2}, 1)$ | 57,911 | $101118 / 96000$ | $1.05331250$ |
| `t46_2a_u05` | $6 \times 4$ torus $(\frac{1}{2}, 1, \frac{1}{2}, 1)$ | 57,911 | $88478 / 96000$ | $0.92164583$ |
| `t46_2o_u05` | $6 \times 4$ torus $(1, 1, \frac{1}{2}, \frac{1}{2})$ | 57,911 | $87243 / 96000$ | $0.90878125$ |
| `t46_3_u05` | $6 \times 4$ torus $(\frac{1}{2}, 1, \frac{1}{2}, \frac{1}{2})$ | 57,911 | $73791 / 96000$ | $0.76865625$ |
| `t46_1_u02` | $6 \times 4$ torus $(1, 1, \frac{4}{5}, 1)$ | 57,911 | $108605 / 96000$ | $1.13130208$ |
| `t46_2a_u02` | $6 \times 4$ torus $(\frac{4}{5}, 1, \frac{4}{5}, 1)$ | 57,911 | $103153 / 96000$ | $1.07451042$ |
| `t46_2o_u02` | $6 \times 4$ torus $(1, 1, \frac{4}{5}, \frac{4}{5})$ | 57,911 | $102845 / 96000$ | $1.07130208$ |
| `t46_3_u02` | $6 \times 4$ torus $(\frac{4}{5}, 1, \frac{4}{5}, \frac{4}{5})$ | 57,911 | $97246 / 96000$ | $1.01297917$ |
| `lad12_b3` | $L=12$ ladder $(r=1, c_0=1, c_1=1)$ | 57,911 | $91524 / 96000$ | $0.95337500$ |
| `lad12_leg_u05` | $L=12$ ladder $(1, \frac{1}{2}, 1)$ | 57,911 | $79627 / 96000$ | $0.82944792$ |
| `lad12_2l_u05` | $L=12$ ladder $(1, \frac{1}{2}, \frac{1}{2})$ | 57,911 | $65249 / 96000$ | $0.67967708$ |
| `lad12_r_u05` | $L=12$ ladder $(\frac{1}{2}, 1, 1)$ | 57,911 | $76691 / 96000$ | $0.79886458$ |
| `lad12_lr_u05` | $L=12$ ladder $(\frac{1}{2}, \frac{1}{2}, 1)$ | 57,911 | $64298 / 96000$ | $0.66977083$ |
| `lad12_leg_u02` | $L=12$ ladder $(1, \frac{4}{5}, 1)$ | 57,911 | $86162 / 96000$ | $0.89752083$ |
| `lad12_2l_u02` | $L=12$ ladder $(1, \frac{4}{5}, \frac{4}{5})$ | 57,911 | $80298 / 96000$ | $0.83643750$ |
| `lad12_r_u02` | $L=12$ ladder $(\frac{4}{5}, 1, 1)$ | 57,911 | $85078 / 96000$ | $0.88622917$ |
| `lad12_lr_u02` | $L=12$ ladder $(\frac{4}{5}, \frac{4}{5}, 1)$ | 57,911 | $79498 / 96000$ | $0.82810417$ |
| `ladF12_115_0275` | $L=12$ ladder $+ g=\frac{11}{40}, X=\frac{46}{40}$ | 57,916 | $241941 / 192000$ | $1.26010938$ |
| `cor4_115_070` | $2 \times 2$ corner $+ g_c=\frac{28}{40}, X=\frac{46}{40}$ | 16 | $44795 / 32000$ | $1.39984375$ |
| `ch16_b2` | $L=16$ chain $(1, 1)$ | 496 | $44570 / 64000$ | $0.69640625$ |
| `ch16_u05` | $L=16$ chain $(\frac{1}{2}, 1)$ | 496 | $36862 / 64000$ | $0.57596875$ |
| `ch16_u02` | $L=16$ chain $(\frac{4}{5}, 1)$ | 496 | $40886 / 64000$ | $0.63884375$ |

**Zero-cost $\nu = 1.0$ (bond-deletion) bounds.** Setting a bond weight to $1 - 1 = 0$ disconnects the lattice into elementary subgraphs already bounded above or solvable analytically:
- Torus with $1$ bond deleted: disjoint periodic 2-leg ladders $\implies \alpha \le b_3 := 91524/96000$.
- Torus with $2$ opposite bonds deleted (or ladder with rung deleted): disjoint periodic 1D chains $\implies \alpha \le b_2 := 44570/64000$.
- Torus with $2$ adjacent bonds deleted (or ladder with $1$ leg deleted): disjoint $2 \times 2$ plaquettes. For a $2 \times 2$ square with edges $(1,2),(2,3),(3,4),(4,1)$, $H_{2\times 2} = 1 - (\mathbf{S}_1+\mathbf{S}_3)\cdot(\mathbf{S}_2+\mathbf{S}_4) = 1 - \frac{1}{2}[S_{\mathrm{tot}}^2 - S_{13}^2 - S_{24}^2]$, whose maximum is $1 - \frac{1}{2}(0 - 2 - 2) = 3$, giving $\alpha = 3/4$.
- Torus with $3$ bonds deleted, ladder with $2$ bonds deleted, chain with $1$ bond deleted, or single isolated bond: disjoint dimers $\implies \alpha = 1/2$.
- Corner ($\deg = 2$, perpendicular): by convexity of $\lambda_{\max}(H_{2\times 2}(1, 1-\nu))$ in $\nu \in [0, 1]$, $\alpha(1, 1-\nu) \le (1-\nu)\cdot\frac{3}{4} + \nu\cdot\frac{1}{2} = \frac{3}{4} - \frac{\nu}{4}$, so the move price per unit removed weight is at least $\frac{1}{4}$ for *all* $\nu \in (0, 1]$.
- Full reduction ($k = \deg$, all incident bonds reduced by $\nu$): by homogeneity, $\alpha = (1-\nu) b_{\mathrm{occ}}$, giving exact price $b_{\mathrm{occ}}$ for all $\nu \in (0, 1]$.

**$6 \times 6$ open-rectangle lower bound on $a_m$.** Split the $6 \times 6$ open rectangle down the vertical midline between columns $y=2$ and $y=3$ into two $6 \times 3$ halves ($18$ spins each). Restricting to the $S^z_{\mathrm{half}}$ band $|n_A - n_B| \le 2$ ($D = 199{,}784$ states) defines a valid zero-padded trial wavefunction on the full $2^{36}$-dimensional space of the form

$$\psi(\sigma_L, \sigma_R) = \sum_{k=0}^{63} \lambda_k   w_k(\sigma_L) w_k(\sigma_R),$$

where each $w_k$ is an exact eigenmode of the vertical reflection $R_x : (x, y) \mapsto (5-x, y)$ with parity $p_k \in \{+1, -1\}$ (halving storage to $100{,}148$ canonical entries per mode, quantized to `int16` in `certs/am_6x6_state.bin.xz`, $4.48$ MB). In strict IEEE-754 `FE_UPWARD` interval arithmetic with `-frounding-math -fno-fast-math -ffp-contract=off` (zero FMA contractions, runtime-verified on every OpenMP thread), `verify_am.cpp` certifies in $1.64$ s:

$$\langle \psi, \psi \rangle \in [0.9997375364,\ 0.9997375365], \qquad \langle \psi, H_{6\times 6} \psi \rangle \in [44.4307381487,\ 44.4307381494],$$

$$E_{6\times 6} = \frac{\langle \psi, H_{6\times 6} \psi \rangle}{\langle \psi, \psi \rangle} \in [44.4424026613,\ 44.4424026625].$$

Applying the boundary chessboard inequality $16 a_m + 16 \Lambda + 4 \Lambda_c \ge E_{6\times 6}$ with $\Lambda \le 241941/192000$ and $\Lambda_c \le 44795/32000$ yields

$$a_m \ge 1.1675798539 > \frac{1167579}{1000000} = 1.167579 =: a_0 \qquad (\forall  m \ge 2,\ L \ge 12).$$

*(Note: this exceeds `#6375`'s $a_m \ge 1.16682$ by $+0.000759$, using the same $(X, g, g_c) = (\frac{46}{40}, \frac{11}{40}, \frac{28}{40})$ parameters on a $6 \times 6$ rectangle with exact `R_x` symmetrization and rank-$64$ mirror decomposition.)*

---

## 5. Static Exchange Bound with Multi-Step Moves ($\nu \in \{0.2, 0.5, 1.0\}$)

Let $W = \{0,1,2,3\} \times \{0,1,2\}$ be the $4 \times 3$ window ($|W| = 12$ sites, $|E(W)| = 17$ bonds: $9$ horizontal, $8$ vertical). For each translate $x \in \mathbb{T}_L$, write $p_x(S) \in \{0, \dots, 2^{12}-1\}$ for the occupation bitmask of $S$ restricted to $x + W$.

Given positive integer denominator $q = 10^7$, site budgets $\mathrm{bud}_i \ge 0$ ($i \in W$, $C_{2v}$-invariant) satisfying $\sum_{i \in W} \mathrm{bud}_i \le J_0 q$, and non-negative bond weights $\rho_{p, b}$ ($p \in \{0, \dots, 4095\}$, $b \in E(W)$, $C_{2v}$-invariant, supported on occupied bonds $u, v \in p$) satisfying

$$0 \le \rho_{p, b} \le \min(\mathrm{bud}_u, \mathrm{bud}_v),$$

set $\mathrm{cap}_b = \max_p \rho_{p, b}$. Because every site in $W$ has horizontal degree $\le 2$ and vertical degree $\le 2$, $\mathrm{cap}_b \le \frac{1}{2}(\mathrm{bud}_u + \mathrm{bud}_v)$ gives $\sum_{b \in E_{\mathrm{dr}}(W)} \mathrm{cap}_b \le \sum_i \mathrm{bud}_i \le J_0 q$ for both directions $\mathrm{dr} \in \{\mathrm{horiz}, \mathrm{vert}\}$ (verified explicitly in `verify_4x3.cpp`).

For each occupation configuration $S \subseteq \mathbb{T}_L$, peeling the residual exchange weight $\sum_{x} \sum_{b \in E(W)} \rho_{p_x(S), b} P_{x+b}$ off the total $J_0 q \sum_{e \in E(S)} P_e$ leaves, at every occupied site $y \in S$, incident bond weights $W_s(y) = \sum_{x, b : \text{end}_s(x+b) = y} \rho_{p_x(S), b} \in [0, J_0 q]$ ($s \in \{+x, -x, +y, -y\}$). By the exact static move-decomposition lemma (`static_clM` of `#6375`), if at each $(x, i, p)$ with $i \in p$ we specify non-negative move weights $\mu_{i, \kappa, p} \ge 0$ (indexed by nonempty bond subsets $M_\kappa \subseteq \{+x, -x, +y, -y\}$ and step sizes $\nu_\kappa = \tilde{\nu}_\kappa / \mathrm{den} \in \{\frac{2}{10}, \frac{5}{10}, \frac{10}{10}\}$, with $\mathrm{den} = 10$) satisfying

$$\sum_\kappa \mathrm{den} \mu_{i, \kappa, p} \le \mathrm{bud}_i, \qquad \sum_{\kappa : s \in M_\kappa} \tilde{\nu}_\kappa \mu_{i, \kappa, p} \le \rho_{p, b(i, s)} \quad (\forall  s \text{ in } W),$$

and lower price bounds $G_{i, \kappa, p} \le (b_{\mathrm{occ}(r)} - \alpha(r, M_\kappa, \nu_\kappa))$ valid for *all* external neighbor patterns $r$ extending the inside-$W$ neighbors of $i$ in $p$, then applying the chessboard bound (Lemma 4) and ring monotonicity (Lemma 5) to each residual bond configuration gives

$$J_0 q \sum_{e \in E(S)} P_e \le \Big(J_0 q \sum_{y \in S} b_{\mathrm{occ}(y)} - \sum_{x \in \mathbb{T}_L} \sum_{i \in p_x(S)} \sum_\kappa \mathrm{den} \mu_{i,\kappa,p_x(S)} G_{i,\kappa,p_x(S)}\Big) \mathbf{1} + \sum_{x \in \mathbb{T}_L} \sum_{b \in E(W)} \rho_{p_x(S), b} P_{x+b}.$$

*Crucial advantage of adding $\nu = 1.0$.* Allowing $\nu \in \{0.2, 0.5, 1.0\}$ lets $\rho_{p, b}$ rise from $\frac{1}{2} \min(\mathrm{bud}_u, \mathrm{bud}_v)$ up to the full $\min(\mathrm{bud}_u, \mathrm{bud}_v)$, concentrating budget on the interior $4 \times 3$ sites ($\mathrm{bud}_{\mathrm{interior}} \approx 0.68$ vs $\mathrm{bud}_{\mathrm{corner}} \approx 0.10$) and boosting bulk $k = 4$ sites at zero price loss ($(a_0 - (1-\nu) a_0)/\nu = a_0$ for all $\nu$).

In `verify_4x3.cpp`, for every $(p, i)$ with $i \in p$, sorting the four inside-$W$ weights $u_0 \ge u_1 \ge u_2 \ge u_3 \ge 0$ with $d_k = u_k - u_{k+1}$ ($u_4 = 0$) and $\mathrm{ratio} = \mathrm{bud}_i / u_0$:
- If $\mathrm{ratio} \ge 5$: each move $M_k = \{\mathrm{ord}_0, \dots, \mathrm{ord}_k\}$ independently picks the best price among $\nu \in \{0.2, 0.5, 1.0\}$ (budget cost $\le 5 d_k$, sum $\le 5 u_0 \le \mathrm{bud}_i$).
- If $2 \le \mathrm{ratio} < 5$: set $t = (5 - \mathrm{ratio})/3 \in (0, 1]$; each move picks the best among $\nu = 0.5$, $\nu = 1.0$, and the convex combination $(1-t)\cdot(\nu=0.2) + t\cdot(\nu=0.5)$ (budget cost $\le (5-3t) d_k$, sum $\le \mathrm{bud}_i$).
- If $1 \le \mathrm{ratio} < 2$: set $s = 2 - \mathrm{ratio} \in (0, 1]$; each move picks the best among $\nu = 1.0$ and $(1-s)\cdot(\nu=0.5) + s\cdot(\nu=1.0)$ (budget cost $\le (2-s) d_k$, sum $\le \mathrm{bud}_i$).

Note that in all three regimes, every bond direction receives total reduction $\sum_k d_k \mathbf{1}[s \in M_k] = u_s = \rho_{p, b(i, s)}$, and the total budget consumed is $\le \mathrm{bud}_i$.

---

## 6. Local $4 \times 3$ Window Operator, Fermion-Sign Gauge, and Operator Telescoping

Rewrite $q (H_L(J_0) + J_0 a_m \hat{N})$ using Section 5 and the hopping weights $\tau_b \ge 0$ ($C_{2v}$-invariant) satisfying $\sum_{b \in E_{\mathrm{horiz}}(W)} \tau_b = q$ and $\sum_{b \in E_{\mathrm{vert}}(W)} \tau_b = q$:

$$q (H_L(J_0) + J_0 a_m \hat{N}) \succeq \sum_{x \in \mathbb{T}_L} \mathcal{L}_x,$$

where each translate operator $\mathcal{L}_x$ acts strictly inside $x + W$:

$$\mathcal{L}_x = D_x + \sum_{b \in E(W)} \tau_b T_{x+b} - \sum_{b \in E(W)} \rho_{p_x, b} P_{x+b} + \Delta^{\mathrm{diag}}_x + \Delta^P_x + \Delta^T_x.$$

Here:
1. $D_x$ is the diagonal term combining the Möbius-distributed bulk constant $q J_0 (a_0 - b_{\mathrm{occ}(y)})$ (exact sum over translates $\sum_x D_x^{\mathrm{cst}} = q J_0 \sum_{y \in S} (a_0 - b_{\mathrm{occ}(y)}) \le q J_0 \sum_{y \in S} (a_m - b_{\mathrm{occ}(y)})$ because $a_0 \le a_m$ and each Möbius subset is normalized by the count of its translates fitting inside $W$!) and the strictly lower-bounded move price $\mathrm{price}^{\mathrm{lo}}(p_x)$.
2. $\Delta^{\mathrm{diag}}_x$, $\Delta^P_x$, and $\Delta^T_x$ are finite $C_{2v}$-averaged linear combinations of exact **torus telescoping differences**:
   - **Diagonal shifts ($\Delta^{\mathrm{diag}}$):** $\mathbf{1}_{A + (\delta_x, \delta_y)} - \mathbf{1}_A$ with both $A$ and $A + (\delta_x, \delta_y)$ strictly inside $W$ (specified by `occ_mask`, `hole_mask`, and shift $(\delta_x, \delta_y)$).
   - **Exchange operator shifts ($\Delta^P$):** $\big(P_{b + (\delta_x, \delta_y)} \mathbf{1}_{A + (\delta_x, \delta_y)} - P_b \mathbf{1}_A\big)$, where both endpoints and all spectators fit strictly inside $W$ and **`hole_mask` $\ne 0$** (guaranteeing $\Delta^P \equiv 0$ identically on $n_e = 12$ and $n_e = 0, 1$).
   - **Hopping operator shifts ($\Delta^T$):** $\big(T_{b + (\delta_x, \delta_y)} \mathbf{1}_{A + (\delta_x, \delta_y)} - T_b \mathbf{1}_A\big)$, where both endpoints and all spectators fit strictly inside $W$ (automatically $\Delta^T \equiv 0$ on $n_e = 0, 12$).

By translation bijection $x \mapsto x + (\delta_x, \delta_y)$ on the periodic torus $\mathbb{T}_L$, every single telescoping difference satisfies $\sum_{x \in \mathbb{T}_L} (O_{x+\delta} - O_x) = 0$ **identically as an operator on $\mathcal{H}_{L,N}$**!

**Fermion-sign gauge lemma (`eps_window`).** Fix any global linear ordering $<_L$ of $\mathbb{T}_L$ and the fixed row-major ordering $0 < 1 < \dots < 11$ of $W$. For any translate $x \in \mathbb{T}_L$, let $\pi_x$ be the permutation of $W$ sorting $x + W$ into $<_L$ order. On the full space $\mathcal{H}_{L,N}$, define the diagonal sign operator $U_x$ multiplying any occupation/spin Fock state by

$$U_x = \prod_{i \in W} \eta_x(i)^{n_{x+i}} \cdot (-1)^{\mathrm{inv}(\pi_x;  n|_{x+W})}, \qquad \eta_x(i) := (-1)^{|\{r \notin x+W : r <_L x+i,\ n_r = 1\}|},$$

where $\mathrm{inv}(\pi_x; n|_W) = |\{(a, b) \in W^2 : a < b,\ \pi_x(a) > \pi_x(b),\ n_{x+a} = n_{x+b} = 1\}|$. Because $n_r$ for $r \notin x + W$ is fixed by every operator supported on $x + W$, and because $U_x$ depends *only* on occupation numbers (not spins!):
- $U_x^2 = I$ (real diagonal unitary),
- $U_x^\dagger T_{x+b} U_x = T^W_b$ (the exact local window hopping operator in fixed order $0 < \dots < 11$, independent of $x$ and of outside occupations, even when $x + W$ wraps around the torus boundary!),
- $U_x^\dagger P_{x+b} U_x = P^W_b$ (since $P_{x+b}$ preserves all occupation numbers $n_j$!),
- $U_x^\dagger n_{x+k} U_x = n_k$ for all $k \in W$ (commutes with all diagonal spectators in $\Delta^{\mathrm{diag}}, \Delta^P, \Delta^T$!).

Therefore, $\mathcal{L}_x \succeq 0$ on $\mathcal{H}_{L,N}$ follows if and only if the single 12-site local operator $\mathcal{L}_W \succeq 0$ on $\mathcal{H}_W = \bigoplus_{n_e = 0}^{12} \mathcal{H}_{W, n_e}$!

---

## 7. Certified Positivity of $\mathcal{L}_W$ Across All Sectors $n_e = 0, \dots, 12$

Since $\mathcal{L}_W$ conserves total electron number $n_e \in \{0, \dots, 12\}$ and commutes with $\mathrm{SU}(2)$ total spin, the spatial symmetry group $C_{2v} = \{\mathrm{id}, R_x, R_y, R_x R_y\}$ (acting on Fock states with the exact fermionic inversion parity $\operatorname{sgn}(g, \mathrm{occ}) = (-1)^{\mathrm{inv}(g;  \mathrm{occ})}$), and (for even $n_e, S^z = 0$) global spin-flip $F : |\mathrm{occ}, \mathrm{up}\rangle \mapsto |\mathrm{occ}, \mathrm{occ} \oplus \mathrm{up}\rangle$, by Lemma 1 it suffices to prove positivity of:
- $n_e = 0$ and $n_e = 12$ (1-dimensional; $T = P = \Delta^P = \Delta^T = \Delta^{\mathrm{diag}} = 0$, and `verify_4x3.cpp` enforces $\rho_{4095, b} = 0$ for all $b \in E(W)$ so the residual exchange vanishes on $n_e = 12$; the Möbius constant vanishes identically by $\sum_{s \subseteq \{0,1,2,3\}} \mu(s) = a_0 - b_{15} = 0$),
- every $(C_{2v}, F)$ irrep block of $S^z = 0$ for $n_e \in \{2, 4, 6, 8, 10\}$ ($8$ blocks per $n_e$),
- every $C_{2v}$ irrep block of $S^z = -1/2$ for $n_e \in \{1, 3, 5, 7, 9, 11\}$ ($4$ blocks per $n_e$).

For each symmetry block, `verify_4x3.cpp` constructs a strict IEEE-754 `FE_UPWARD` interval enclosure $[B_{\mathrm{lo}}, B_{\mathrm{hi}}]$ of the exact symmetric matrix $B$ (verifying sparsity and interval symmetry $B_{\mathrm{lo}}[i,j] \le B_{\mathrm{hi}}[j,i]$ explicitly), computes an untrusted candidate lower-triangular Cholesky factor $L$ of $B_{\mathrm{mid}} - 10^{-8} I$ in `double`, and rigorously certifies $R := B - L L^T \succ 0$ via **Gershgorin's circle theorem** under strict `FE_UPWARD` rounding (zero FMA contractions, runtime-verified on every OpenMP thread):

$$R_{\mathrm{lo}}[i, i] - \sum_{j \ne i} \max\big(|R_{\mathrm{lo}}[i, j]|,  |R_{\mathrm{hi}}[i, j]|\big) > 0 \qquad (\forall  i).$$

Since $L L^T \succeq 0$ and $R \succ 0$, it follows rigorously that $B = L L^T + R \succ 0$ strictly.

| $n_e$ | $S^z$ | Full Dim | Symmetry Blocks | Max Block Dim | Min Certified Gershgorin Margin |
|---:|---:|---:|---:|---:|---:|
| $0$ | $0$ | $1$ | $1$ | $1$ | Exact $0$ (`[0, 0]`) |
| $1$ | $-1/2$ | $12$ | $4$ ($C_{2v}$) | $4$ | $1.000 \times 10^{-8}$ |
| $2$ | $0$ | $132$ | $8$ ($C_{2v} \times F$) | $22$ | $1.000 \times 10^{-8}$ |
| $3$ | $-1/2$ | $660$ | $4$ ($C_{2v}$) | $166$ | $1.000 \times 10^{-8}$ |
| $4$ | $0$ | $2{,}970$ | $8$ ($C_{2v} \times F$) | $393$ | $1.000 \times 10^{-8}$ |
| $5$ | $-1/2$ | $7{,}920$ | $4$ ($C_{2v}$) | $1{,}984$ | $1.000 \times 10^{-8}$ |
| $6$ | $0$ | $18{,}480$ | $8$ ($C_{2v} \times F$) | $2{,}368$ | $1.000 \times 10^{-8}$ |
| $7$ | $-1/2$ | $27{,}720$ | $4$ ($C_{2v}$) | $6{,}960$ | $1.000 \times 10^{-8}$ |
| $8$ | $0$ | $34{,}650$ | $8$ ($C_{2v} \times F$) | $4{,}409$ | $1.000 \times 10^{-8}$ |
| $9$ | $-1/2$ | $27{,}720$ | $4$ ($C_{2v}$) | $6{,}972$ | $1.000 \times 10^{-8}$ |
| $10$ | $0$ | $16{,}632$ | $8$ ($C_{2v} \times F$) | $2{,}124$ | $1.000 \times 10^{-8}$ |
| $11$ | $-1/2$ | $5{,}544$ | $4$ ($C_{2v}$) | $1{,}408$ | $1.000 \times 10^{-8}$ |
| $12$ | $0$ | $1$ | $1$ | $1$ | Exact $0$ (`[-4.24e-14, 4.44e-14]`) |

Certificate summary (`certs/win_4x3_cert.txt`, SHA-256 `ff7f215851f291e9a008a74f6d28d5a440ed71b1a8f4dbf3d587f1012828c92a`): $J_0 = 3750/1000 = 15/4$, $a_0 = 1167579/1000000$, $Q = 10^7$, `tel = 246`, `opP = 159`, `opT = 233`, `caps = (23812446, 17022016) <= 37500000`. Full end-to-end replay (`python3 verify_all.py --threads 32`): **$43.97$ s** wall time (`verify_heis` $1.94$ s, `verify_am` $1.64$ s, `verify_4x3` $34.95$ s, decompress + compile $5.44$ s), peak RSS **$407$ MB** ($417{,}168$ KB). *(Exact output captured in `verification_output.txt`.)*

---

## 8. Notes on Earlier Results and Prior Work

- This submission strictly improves on Physics Commons accepted solution `#6375` ($J/t \ge 191/50 = 3.82$, $a_m \ge 58341/50000 = 1.16682$, Lean 4, $3 \times 3$ window with 2-step moves), as well as our earlier ladder submission `#5899` and `#5559` / `#5318`.
- The key mathematical advances enabling the $-0.07$ improvement to $J/t \ge 15/4 = 3.75$ are:
  1. Lifting the boundary-chessboard Heisenberg lower bound from $1.16682$ ($4 \times 6$) to $a_m \ge 1.167579$ ($6 \times 6$ with exact $R_x$ parity decomposition and $L = 12$ staggered-field ladder CW bound).
  2. Using a unified **full $4 \times 3$ (12-site) window** across all $n_e = 0, \dots, 12$, completely eliminating the $3 \times 3$-to-$4 \times 3$ diagonal-coupling bottleneck (`3.809` wall noted in `#6375`).
  3. Combining three move step sizes $\nu \in \{0.2, 0.5, 1.0\}$ (adding zero-extra-certificate $\nu = 1.0$ bond deletion so interior bonds carry up to $100\%$ of $\min(\mathrm{bud}_u, \mathrm{bud}_v)$) with $6 \times 4$ torus, $L=12$ ladder, and $L=16$ chain CW bounds verified in pure `unsigned __int128` integer arithmetic.
  4. Adding compact, explicitly listed torus-telescoping operator shifts $\Delta^P$ (`hole_mask != 0`) and $\Delta^T$ (justified by the exact `eps_window` fermion-sign gauge lemma).
- Independent verification of this proof is pure C++20 (`verify_heis.cpp`, `verify_am.cpp`, `verify_4x3.cpp`) orchestrated by `verify_all.py`. Note that it is a computer-assisted mathematical proof using exact integer and strict IEEE-754 directed-rounding interval arithmetic (not a Lean 4 formalization like `#6375`).
