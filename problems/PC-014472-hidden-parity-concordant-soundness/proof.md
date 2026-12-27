# Refutation of Agreement-Only Soundness for the Hidden-Parity Concordant Circuit (`PC-14472`)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** Physics Commons `PC-14472` (`PC-014472`), *Agreement-only soundness for the hidden-parity concordant circuit* (from B. K. Das and L. Priyadarshi, *A Framework for Classical Verification of a Remote Quantum Processor via Degenerate Concordant Circuits, with Application to Randomness Generation*, `arXiv:2610.08185v3`, 2026).

---

## Main Result

**Answer: No.** The polynomial-round agreement test does **not** remain sound against randomized polynomial-time classical servers given the public compiled gates $\{G_t, b_t\}_{t=1}^L$ and the tilted product measurement basis $M$.

Specifically, we construct an explicit classical decompilation and sampling algorithm running in time $O(L + R n) = O(R n) = \mathrm{poly}(n)$ that, for every even $n \ge 6$ with tilt angle $0 < \theta < \pi/8$ (which holds deterministically for all sufficiently large $n$ since $\theta = \Theta(1/\sqrt{n}) \to 0$) and **every** valid instance of the protocol—independent of the weight class of $s$, the choice of supports $\{b_t\}_{t=1}^L$ (including schedules leaving an arbitrary subset of qubits untouched), the affine permutations $\{P_t\}$, the Haar-random local frames $\{U_t\}$, and the tilt axes $\{\hat n_q\}$—produces round-by-round agreement signs
$$g_r = (-1)^{\langle s, x_r\rangle + \langle u_L, y_r\rangle + \beta_L} \in \{\pm 1\} \qquad (r = 1, \dots, R)$$
with the **exact same joint probability distribution** as the honest quantum device: independent $\pm 1$ random variables of mean $A$. Consequently:

1. **Zero acceptance-probability gap (Theorem 1):** The classical server's acceptance probability equals the honest quantum device's acceptance probability **identically** (total variation distance $0$ on the agreement statistic $\hat S$ in exact arithmetic, and $\mathrm{negl}(n)$ under $\mathrm{poly}(n)$-bit finite-precision representations).
2. **Super-honest acceptance probability $1$ on covering schedules (Corollary 1):** Whenever every qubit is touched by at least one gate ($\mathcal{U} = \emptyset$, directly observable from $\{b_t\}$), a greedy discrepancy-balancing variant satisfies $|\hat S - A| \le 1/R$ deterministically for every $R \ge 1$, achieving acceptance probability **$1$** whenever $R \ge 1/(\tau^2(1 - A^2))$ and strictly outperforming the honest quantum device (whose acceptance probability is $\approx \operatorname{erf}(\tau/\sqrt{2}) < 1$).
3. **Simultaneous pass on the full two-test protocol (Corollary 2):** The i.i.d. decompiling server also reproduces the exact weighted output distribution $\tilde p(y) = p_\lambda(y)$ and second-moment profile $m_2(y)$ of `arXiv:2610.08185`, passing both the agreement test and the weighted collision test with the exact honest mean and variance. Thus the explicit three-qubit concordant construction of Appendix C of `arXiv:2610.08185` does not hide its secret in the sense of Definition 4 of that work.

---

## 1. Protocol Setup and Notation

Fix an even integer $n \ge 6$ and depth $L = \Theta(n)$. We write $\sigma_1 = X$, $\sigma_2 = Y$, $\sigma_3 = Z$, and $I_2$ for the single-qubit Pauli and identity matrices, and for any $v \in \mathbb{F}_2^m$ we write $Z^v := \bigotimes_{k} Z^{v_k}$ and $X^v := \bigotimes_k X^{v_k}$.

Following `PC-14472` and Section IV.3 / Appendix C of `arXiv:2610.08185v3`:

- The client samples a nonzero secret parity $s \in \mathbb{F}_2^n$ (from any weight class with superpolynomially many strings, e.g., $|s| \ge 3$ or $|s| = w(n)$), and sets $u_0 = s$, $\beta_0 = 0$, and $U_0 = I_2^{\otimes n}$.
- At each layer $t = 1, \dots, L$:
  1. The client selects an ordered three-qubit support $b_t = (q_{t,0}, q_{t,1}, q_{t,2}) \subset \{1, \dots, n\}$ crossing the central $n/2$-qubit cut such that $u_{t-1}|_{b_t} \neq 0$.
  2. Writing $u := u_{t-1}|_{b_t} \in \mathbb{F}_2^3 \setminus \{0\}$, the eight basis labels $\{0, 1\}^3$ split into the even coset $S_0 = \{x \in \{0,1\}^3 : \langle u, x\rangle = 0\}$ and odd coset $S_1 = \{x \in \{0,1\}^3 : \langle u, x\rangle = 1\}$, each ordered lexicographically as $\{|00\rangle, |01\rangle, |10\rangle, |11\rangle\}$. The sector unitary $B_t \in U(8)$ acts as $W = (I_2 \otimes H) W_{\mathrm{Bell}}$ on $S_0$ and as $W \cdot \mathrm{CZ}$ on $S_1$, where $W_{\mathrm{Bell}} |jk\rangle = (Z^j \otimes X^k)(|00\rangle + |11\rangle)/\sqrt{2}$ and $\mathrm{CZ} = \operatorname{diag}(1, 1, 1, -1)$.
  3. The client samples a uniformly random invertible affine map $P_t(v) = K_t v \oplus c_t$ on $\mathbb{F}_2^3$ ($K_t \in GL(3, \mathbb{F}_2)$, $c_t \in \mathbb{F}_2^3$), viewed as the permutation matrix $P_t |v\rangle = |K_t v \oplus c_t\rangle$, and updates
     $$u_t|_{b_t} = (K_t^{-1})^T (u_{t-1}|_{b_t}), \qquad u_t|_{b_t^c} = u_{t-1}|_{b_t^c}, \qquad \beta_t = \beta_{t-1} \oplus \langle u_t|_{b_t}, c_t\rangle.$$
  4. The client replaces the three single-qubit frames on $b_t$ by independent Haar-random $U_{t, q} \in U(2)$ (keeping $U_{t, q} = U_{t-1, q}$ for $q \notin b_t$) and publishes the compiled three-qubit gate
     $$G_t = U_t|_{b_t} \, P_t \, B_t \, (U_{t-1}|_{b_t})^\dagger$$
     together with its support $b_t$.
- With tilt angle $\theta = \Theta(1/\sqrt{n})$ and independent random unit vectors $\hat n_q \in \mathbb{R}^3$, the client sets $\Omega_q = \exp(-i\theta \hat n_q \cdot \vec{\sigma})$ and publishes the product measurement basis
  $$M = \bigotimes_{q=1}^n M_q, \qquad M_q = U_{L, q} \Omega_q.$$
  The honest single-qubit visibility factor is
  $$a_q := \langle 0 | \Omega_q^\dagger Z \Omega_q | 0 \rangle = \langle 0 | \Omega_q Z \Omega_q^\dagger | 0 \rangle = 1 - 2\sin^2\theta\,(1 - n_{q,z}^2) \in [\cos(2\theta),\, 1],$$
  and the honest parity visibility is $A = \prod_{q : (u_L)_q = 1} a_q$.
- Across $R = \mathrm{poly}(n)$ rounds, the client sends independent uniform challenges $x_r \in \{0,1\}^n$, receives outcomes $y_r \in \{0,1\}^n$, computes
  $$g_r = (-1)^{\langle s, x_r\rangle + \langle u_L, y_r\rangle + \beta_L}, \qquad \hat S = \frac{1}{R}\sum_{r=1}^R g_r,$$
  and accepts if and only if $|\hat S - A| \le \tau \sqrt{(1 - A^2)/R}$ for fixed $\tau > 0$.

Notice that by construction, for the full circuit $C = G_L \cdots G_1$, the global parity operator satisfies the exact telescoping relation (Appendix E of `arXiv:2610.08185v3`):
$$C \, Z^s \, C^\dagger \;=\; (-1)^{\beta_L} U_L Z^{u_L} U_L^\dagger. \tag{1}$$

Let $\mathcal{T} := \bigcup_{t=1}^L b_t \subseteq \{1, \dots, n\}$ denote the set of qubits touched by at least one gate, and let $\mathcal{U} := \{1, \dots, n\} \setminus \mathcal{T}$ denote the untouched qubits. Since $u_{L-1}|_{b_L} \neq 0$ and $K_L \in GL(3, \mathbb{F}_2)$ is invertible, we always have $u_L|_{b_L} \neq 0$, so $u_L|_{\mathcal{T}} \neq 0$.

---

## 2. Exact Algebraic Structure of the Sector Unitary $B_t$

The vulnerability stems from an exact Clifford–$\mathrm{CCZ}$ decomposition of $B_t$ that treats the input $Z$-Pauli basis asymmetrically relative to $X$ and $Y$.

### Lemma 1 (Exact Clifford–$\mathrm{CCZ}$ Factorization of $B_t$)

1. The two-qubit dense Bell entangler satisfies $W = (I_2 \otimes H) W_{\mathrm{Bell}} = \mathrm{CZ}(H \otimes H)$, a real orthogonal two-qubit Clifford unitary satisfying
   $$W (Z \otimes I_2) W^\dagger = X \otimes Z, \qquad W (I_2 \otimes Z) W^\dagger = Z \otimes X, \qquad W (Z \otimes Z) W^\dagger = Y \otimes Y. \tag{2}$$
2. For every $u \in \mathbb{F}_2^3 \setminus \{0\}$, let $p = \max\{k \in \{0,1,2\} : u_k = 1\}$ and $\{a, b\} = \{0,1,2\} \setminus \{p\}$ with $a < b$. Define the invertible linear permutation $L_u \in GL(3, \mathbb{F}_2)$ on computational basis vectors by
   $$L_u |x_0, x_1, x_2\rangle = |\langle u, x\rangle,\, x_a,\, x_b\rangle.$$
   Then $B_t$ admits the exact factorization
   $$B_t \;=\; L_u^\dagger \, (I_2 \otimes W) \, \mathrm{CCZ} \, L_u, \tag{3}$$
   where $\mathrm{CCZ} = \operatorname{diag}(1, 1, 1, 1, 1, 1, 1, -1)$ is the three-qubit controlled-controlled-$Z$ gate. Consequently, every compiled gate factors as
   $$G_t \;=\; (U_t|_{b_t} \, X^{c_t}) \, C_{\mathrm{out}} \, \mathrm{CCZ} \, L_u \, (U_{t-1}|_{b_t})^\dagger, \tag{4}$$
   where $M := K_t L_u^\dagger \in GL(3, \mathbb{F}_2)$ and $C_{\mathrm{out}} := M (I_2 \otimes W)$ is a real orthogonal three-qubit Clifford unitary.
3. For every $\gamma \in \mathbb{F}_2^3 \setminus \{0\}$,
   $$\mathrm{CCZ} \, X^\gamma \, \mathrm{CCZ} \;=\; X^\gamma D_\gamma, \qquad D_\gamma = \frac{1}{2}\sum_{w \in \gamma^\perp} s_\gamma(w)\, Z^w, \tag{5}$$
   where $\gamma^\perp = \{w \in \mathbb{F}_2^3 : \langle w, \gamma\rangle = 0\}$ is a $2$-dimensional $\mathbb{F}_2$-subspace, $s_\gamma(w) \in \{\pm 1\}$ for all $w \in \gamma^\perp$, and $\prod_{w \in \gamma^\perp} s_\gamma(w) = -1$.

**Proof.**

*Part 1.* For $(j, k) \in \{0,1\}^2$,
$$\mathrm{CNOT}_{1\to 2}(H \otimes I_2)|jk\rangle = \mathrm{CNOT}_{1\to 2}\frac{|0\rangle + (-1)^j|1\rangle}{\sqrt{2}}|k\rangle = \frac{|0, k\rangle + (-1)^j |1, k \oplus 1\rangle}{\sqrt{2}} = (Z^j \otimes X^k)|\Phi^+\rangle = W_{\mathrm{Bell}}|jk\rangle.$$
Hence $W = (I_2 \otimes H)\mathrm{CNOT}_{1\to 2}(H \otimes I_2) = \bigl[(I_2 \otimes H)\mathrm{CNOT}_{1\to 2}(I_2 \otimes H)\bigr](H \otimes H) = \mathrm{CZ}(H \otimes H)$, which is manifestly real orthogonal and Clifford. Conjugating $Z \otimes I_2$ gives $\mathrm{CZ}(X \otimes I_2)\mathrm{CZ} = X \otimes Z$; conjugating $I_2 \otimes Z$ gives $\mathrm{CZ}(I_2 \otimes X)\mathrm{CZ} = Z \otimes X$; multiplying them gives $(X \otimes Z)(Z \otimes X) = (-iY) \otimes (iY) = Y \otimes Y$.

*Part 2.* Because $u_p = 1$ and $u_k = 0$ for all $k > p$, within either coset $\langle u, x\rangle = c \in \{0, 1\}$ the bit $x_p$ is uniquely determined by the remaining bits via $x_p = c \oplus \sum_{r < p} u_r x_r$. Thus $L_u$ is an invertible linear map over $\mathbb{F}_2^3$. To see that $L_u$ preserves lexicographic order on each coset, let $x, x' \in \{0,1\}^3$ satisfy $\langle u, x\rangle = \langle u, x'\rangle = c$ and $(x_a, x_b) <_{\mathrm{lex}} (x'_a, x'_b)$, and let $m \in \{a, b\}$ be the first index in $\{a, b\}$ at which $x_m \neq x'_m$ (so $x_m = 0 < 1 = x'_m$). For every index $k < m$: if $k \in \{a, b\}$ then $x_k = x'_k$ by definition of $m$; if $k = p$, then every $r < p$ satisfies $r < m$ and $r \in \{a, b\}$, so $x_r = x'_r$ for all $r < p$, whence $x_p = c \oplus \sum_{r<p} u_r x_r = c \oplus \sum_{r<p} u_r x'_r = x'_p$. Thus $m$ is also the first index in $\{0,1,2\}$ where $x$ and $x'$ differ, proving $x <_{\mathrm{lex}} x'$. Therefore, in $L_u$-coordinates $|c, j, k\rangle$, the even coset is $|0\rangle \otimes |jk\rangle$ and the odd coset is $|1\rangle \otimes |jk\rangle$ in exact lexicographic order. Applying $W$ on $c = 0$ and $W \cdot \mathrm{CZ}$ on $c = 1$ is precisely $(I_2 \otimes W)\,\mathrm{CCZ}$, establishing (3). Since $P_t |v\rangle = |K_t v \oplus c_t\rangle = X^{c_t} K_t |v\rangle$ and $X^{c_t} \in U(2)^{\otimes 3}$, equation (4) follows immediately.

*Part 3.* Writing $\mathrm{CCZ}|v\rangle = (-1)^{v_0 v_1 v_2}|v\rangle$, we have $\mathrm{CCZ} X^\gamma \mathrm{CCZ} = X^\gamma D_\gamma$, where $D_\gamma |v\rangle = (-1)^{f_\gamma(v)} |v\rangle$ and $f_\gamma(v) = v_0 v_1 v_2 \oplus (v_0 \oplus \gamma_0)(v_1 \oplus \gamma_1)(v_2 \oplus \gamma_2)$. Clearly $f_\gamma(v \oplus \gamma) = f_\gamma(v)$, so $f_\gamma$ factors through the quotient $\mathbb{F}_2^3 / \langle \gamma \rangle$, whose dual is $\gamma^\perp$. Checking the three Hamming weights up to coordinate permutation:
- $|\gamma| = 1$ ($\gamma = 100$): $f_{100}(v) = v_1 v_2$, so $(-1)^{f_{100}(v)} = \frac{1}{2}(1 + (-1)^{v_1} + (-1)^{v_2} - (-1)^{v_1 \oplus v_2})$, giving signs $(+1, +1, +1, -1)$ on $\gamma^\perp = \{000, 010, 001, 011\}$ (product $-1$).
- $|\gamma| = 2$ ($\gamma = 110$): $f_{110}(v) = (1 \oplus v_0 \oplus v_1) v_2$, so with $y_1 = v_0 \oplus v_1, y_2 = v_2$ we have $(-1)^{f_{110}(v)} = \frac{1}{2}(1 - (-1)^{y_1} + (-1)^{y_2} + (-1)^{y_1 \oplus y_2})$, giving signs $(+1, -1, +1, +1)$ on $\gamma^\perp = \{000, 110, 001, 111\}$ (product $-1$).
- $|\gamma| = 3$ ($\gamma = 111$): with $y_1 = v_0 \oplus v_1, y_2 = v_0 \oplus v_2$, $f_{111}(v) = (1 \oplus y_1)(1 \oplus y_2)$, so $(-1)^{f_{111}(v)} = \frac{1}{2}(1 - (-1)^{y_1} - (-1)^{y_2} - (-1)^{y_1 \oplus y_2})$, giving signs $(+1, -1, -1, -1)$ on $\gamma^\perp = \{000, 110, 101, 011\}$ (product $-1$). $\square$

---

## 3. Exact Local Input-Frame Recovery from a Single Gate $G_t$

We now define an explicit, closed-form $3 \times 3$ real symmetric matrix $M_1^{(i)}(G_t)$ for each input qubit $i \in \{0, 1, 2\}$ of $G_t$, and prove purely analytically that its **unique** top eigenvector is the exact secret input Bloch axis $\pm U_{t-1, (b_t)_i} Z U_{t-1, (b_t)_i}^\dagger$, with a universal spectral gap $\ge \frac{1}{2}$.

For any $G \in U(8)$ and input index $i \in \{0, 1, 2\}$, let $(\sigma_a)_i$ denote $\sigma_a$ acting on local qubit $i$ and $I_2$ on the other two qubits ($a \in \{1, 2, 3\}$), and set
$$Q_a := G (\sigma_a)_i G^\dagger.$$
For each output qubit $j \in \{0, 1, 2\}$, let $\mathcal{R}_j(Q) \in \mathbb{C}^{4 \times 16}$ denote the operator-Schmidt matricization of $Q \in \mathbb{C}^{8 \times 8}$ across the bipartition $(j \mid \{0,1,2\} \setminus \{j\})$: in the orthonormal Pauli operator bases $\{\frac{1}{\sqrt{2}} P_j\}_{P_j \in \{I, X, Y, Z\}}$ on qubit $j$ and $\{\frac{1}{2} P_{j^c}\}_{P_{j^c} \in \{I, X, Y, Z\}^2}$ on $j^c$, if $Q = \sum_{P_j, P_{j^c}} c_{P_j, P_{j^c}} P_j \otimes P_{j^c}$, then the normalized matricization $\widetilde{R}_j(Q) := \mathcal{R}_j(Q)/\sqrt{8}$ has entries
$$\bigl(\widetilde{R}_j(Q)\bigr)_{P_j,\, P_{j^c}} \;=\; c_{P_j, P_{j^c}}, \qquad \|\widetilde{R}_j(Q)\|_F^2 = \frac{1}{8}\operatorname{tr}(Q^\dagger Q) = 1.$$
Define the $4 \times 4$ matrices
$$\widetilde{A}_{j, ab} := \widetilde{R}_j(Q_a)\,\widetilde{R}_j(Q_b)^\dagger, \qquad \widetilde{S}_{j, ab} := \frac{1}{2}\bigl(\widetilde{A}_{j, ab} + \widetilde{A}_{j, ba}\bigr), \qquad \widetilde{S}_{j, \mathrm{tr}} := \sum_{c=1}^3 \widetilde{A}_{j, cc},$$
and the $3 \times 3$ real symmetric matrix
$$M_1^{(i)}(G)_{ab} \;:=\; \frac{1}{3} \sum_{j=0}^2 \operatorname{Re}\operatorname{tr}\!\bigl(\widetilde{S}_{j, ab}\,\widetilde{S}_{j, \mathrm{tr}}\bigr) \qquad (a, b \in \{1, 2, 3\}). \tag{6}$$

### Lemma 2 (Local Invariance, $SO(3)$-Covariance, and Exact Diagonality)

Let $G_t = U_t|_{b_t} P_t B_t (U_{t-1}|_{b_t})^\dagger$ be any valid compiled gate, and for $i \in \{0, 1, 2\}$ let $R_{t-1, i} \in SO(3)$ be the Bloch rotation of $U_{t-1, (b_t)_i}$, defined by
$$U_{t-1, (b_t)_i} \, \sigma_b \, U_{t-1, (b_t)_i}^\dagger \;=\; \sum_{a=1}^3 (R_{t-1, i})_{ab}\, \sigma_a$$
(so the third column $R_{t-1, i} \hat e_3$ is the Bloch vector of $U_{t-1, (b_t)_i} Z U_{t-1, (b_t)_i}^\dagger$). Then:
$$M_1^{(i)}(G_t) \;=\; R_{t-1, i}\, M_1^{(i)}(K_t B_t)\, R_{t-1, i}^T, \tag{7}$$
and $M_1^{(i)}(K_t B_t) = \operatorname{diag}(\lambda_x, \lambda_y, \lambda_z)$ is **strictly diagonal** in the standard $(X, Y, Z)$ basis.

**Proof.**

*Left-$U(2)^{\otimes 3}$-invariance.* Replacing $G \mapsto V G$ with $V = V_0 \otimes V_1 \otimes V_2 \in U(2)^{\otimes 3}$ conjugates $Q_a \mapsto V Q_a V^\dagger$, which transforms $\widetilde{R}_j(Q_a) \mapsto W_j \widetilde{R}_j(Q_a) W_{j^c}^\dagger$ for unitary $4 \times 4$ and $16 \times 16$ adjoint matrices $W_j, W_{j^c}$. Hence $\widetilde{A}_{j, ab} \mapsto W_j \widetilde{A}_{j, ab} W_j^\dagger$ and $\widetilde{S}_{j, \mathrm{tr}} \mapsto W_j \widetilde{S}_{j, \mathrm{tr}} W_j^\dagger$, leaving every trace $\operatorname{tr}(\widetilde{S}_{j, ab}\widetilde{S}_{j, \mathrm{tr}})$ identically unchanged. In particular, both $U_t|_{b_t}$ and the affine shift $X^{c_t}$ in $P_t = X^{c_t} K_t$ drop out of $M_1^{(i)}(G_t)$.

*Right-$SO(3)$-covariance.* In $G_t (\sigma_a)_i G_t^\dagger$, the single-qubit factors $U_{t-1, (b_t)_k}$ for $k \neq i$ cancel against their adjoints on $I_2$, while on qubit $i$ we have $U_{t-1, (b_t)_i}^\dagger \sigma_a U_{t-1, (b_t)_i} = \sum_{b=1}^3 (R_{t-1, i})_{ab} \sigma_b$. Thus $Q_a(G_t) = \sum_{b=1}^3 (R_{t-1, i})_{ab} Q_b(K_t B_t)$ (up to left-conjugation by $U_t|_{b_t} X^{c_t}$). By orthogonality $R_{t-1, i}^T R_{t-1, i} = I_3$, $\widetilde{S}_{j, \mathrm{tr}}$ is invariant under $R_{t-1, i}$, while $\widetilde{S}_{j, ab}$ transforms by congruence $R_{t-1, i} (\cdot) R_{t-1, i}^T$, proving (7).

*Exact diagonality of $M_1^{(i)}(K_t B_t)$.* Set $H_{\mathrm{base}} := K_t B_t = C_{\mathrm{out}} \mathrm{CCZ} L_u$.
1. Because $L_u$ is a linear permutation of computational basis states, $L_u Z_i L_u^\dagger = Z^\alpha$ for some $\alpha \in \mathbb{F}_2^3 \setminus \{0\}$. Since $\mathrm{CCZ}$ is diagonal, it commutes with $Z^\alpha$, and since $C_{\mathrm{out}}$ is Clifford, $P^{(z)} := H_{\mathrm{base}} Z_i H_{\mathrm{base}}^\dagger = C_{\mathrm{out}} Z^\alpha C_{\mathrm{out}}^\dagger$ is a **single signed three-qubit Pauli product** ($\in U(2)^{\otimes 3}$). Therefore $H_{\mathrm{base}} Z_i = P^{(z)} H_{\mathrm{base}}$. Applying left-$U(2)^{\otimes 3}$-invariance and right-$SO(3)$-covariance with the Bloch rotation $R(Z_i) = \operatorname{diag}(-1, -1, +1)$ yields
   $$M_1^{(i)}(H_{\mathrm{base}}) = M_1^{(i)}(P^{(z)} H_{\mathrm{base}}) = M_1^{(i)}(H_{\mathrm{base}} Z_i) = \operatorname{diag}(-1, -1, 1)\, M_1^{(i)}(H_{\mathrm{base}})\, \operatorname{diag}(-1, -1, 1),$$
   forcing $M_1^{(i)}(H_{\mathrm{base}})_{xz} = M_1^{(i)}(H_{\mathrm{base}})_{zx} = M_1^{(i)}(H_{\mathrm{base}})_{yz} = M_1^{(i)}(H_{\mathrm{base}})_{zy} = 0$.
2. By Lemma 1, $K_t, L_u, \mathrm{CCZ}$, and $W$ are all real orthogonal matrices, so $H_{\mathrm{base}}^* = H_{\mathrm{base}}$. Under entrywise complex conjugation, $X^* = X$, $Z^* = Z$, and $Y^* = -Y$, so $(Q_x, Q_y, Q_z)^* = (Q_x, -Q_y, Q_z)$. Consequently $\widetilde{A}_{j, aa}^* = \widetilde{A}_{j, aa}$ for all $a \in \{x, y, z\}$ (hence $\widetilde{S}_{j, \mathrm{tr}}^* = \widetilde{S}_{j, \mathrm{tr}}$), whereas $\widetilde{S}_{j, xy}^* = -\widetilde{S}_{j, xy}$. Taking the complex conjugate of the real scalar $\operatorname{Re}\operatorname{tr}(\widetilde{S}_{j, xy} \widetilde{S}_{j, \mathrm{tr}})$ negates it, forcing $M_1^{(i)}(H_{\mathrm{base}})_{xy} = M_1^{(i)}(H_{\mathrm{base}})_{yx} = 0$. $\square$

---

### Lemma 3 (Universal Sharp Spectral Gap $\lambda_z - \max(\lambda_x, \lambda_y) \ge \frac{1}{2}$)

For every $u \in \mathbb{F}_2^3 \setminus \{0\}$, every $K_t \in GL(3, \mathbb{F}_2)$, and every $i \in \{0, 1, 2\}$, the diagonal entries $(\lambda_x, \lambda_y, \lambda_z)$ of $M_1^{(i)}(K_t B_t)$ satisfy
$$\lambda_z - \max(\lambda_x, \lambda_y) \;\ge\; \frac{1}{2}. \tag{8}$$
In particular, $\pm U_{t-1, (b_t)_i} Z U_{t-1, (b_t)_i}^\dagger$ is uniquely determined as the top eigenvector of $M_1^{(i)}(G_t)$ with spectral gap at least $\frac{1}{2}$.

**Proof.**

Write $\widetilde{A}_{j, a} := \widetilde{A}_{j, aa}$ ($a \in \{x, y, z\}$), which is a Hermitian positive semidefinite $4 \times 4$ matrix of trace $1$, and set $p_j(a, b) := \operatorname{tr}(\widetilde{A}_{j, a} \widetilde{A}_{j, b}) \in [0, 1]$. From (6) we have $\lambda_a = \frac{1}{3}\sum_{j=0}^2 \sum_{b \in \{x, y, z\}} p_j(a, b)$, so
$$\lambda_z - \lambda_x = \frac{1}{3}\sum_{j=0}^2 \Delta_j(z, x), \qquad \lambda_z - \lambda_y = \frac{1}{3}\sum_{j=0}^2 \Delta_j(z, y), \tag{9}$$
where
$$\Delta_j(z, x) := p_j(z, z) + p_j(z, y) - p_j(x, x) - p_j(x, y), \qquad \Delta_j(z, y) := p_j(z, z) + p_j(z, x) - p_j(y, y) - p_j(x, y).$$

Let $L_u Z_i L_u^\dagger = Z^\alpha$ and $L_u X_i L_u^\dagger = X^\gamma$; since $X_i Z_i = -Z_i X_i$, we have $\alpha, \gamma \in \mathbb{F}_2^3 \setminus \{0\}$ with $\langle \alpha, \gamma\rangle = 1$, hence $\alpha \notin \gamma^\perp$. Set $P^{(z)} := C_{\mathrm{out}} Z^\alpha C_{\mathrm{out}}^\dagger$, $P_0 := C_{\mathrm{out}} X^\gamma C_{\mathrm{out}}^\dagger$, $P'_0 := i P_0 P^{(z)} = C_{\mathrm{out}}(i X^\gamma Z^\alpha) C_{\mathrm{out}}^\dagger$, and for each $w \in \gamma^\perp$ set $S_w := C_{\mathrm{out}} Z^w C_{\mathrm{out}}^\dagger$. By Lemma 1(3),
$$Q_z = P^{(z)}, \qquad Q_x = \frac{1}{2}\sum_{w \in \gamma^\perp} s_\gamma(w)\, P_0 S_w, \qquad Q_y = \frac{1}{2}\sum_{w \in \gamma^\perp} s_\gamma(w)\, P'_0 S_w.$$
Let $\mathcal{P}_3 / \{\pm 1, \pm i\} \cong \mathbb{F}_2^6$ be the unsigned three-qubit Pauli group, and write $W_{\mathrm{stab}} := \{S_w : w \in \gamma^\perp\}$ (mod phase), which is a $4$-element abelian subgroup of $\mathcal{P}_3 / \{\pm 1, \pm i\}$. Note that $P^{(z)}, P_0, P'_0$ all commute with $W_{\mathrm{stab}}$ (since $Z^\alpha$ and $X^\gamma$ commute with every $Z^w$ for $w \in \gamma^\perp$), none of them lies in $W_{\mathrm{stab}}$ (since $\alpha \notin \gamma^\perp$ and $\gamma \neq 0$), and $P_0$ anticommutes with $P^{(z)}$.

**Step 1: Exact diagonality of $\widetilde{A}_{j, x}$, $\widetilde{A}_{j, y}$, and $\widetilde{A}_{j, z}$ in the Pauli basis of output qubit $j$.**
Fix an output qubit $j \in \{0, 1, 2\}$. Clearly $Q_z = P^{(z)}$ is a single Pauli, so $\widetilde{A}_{j, z} = |P^{(z)}_j\rangle\langle P^{(z)}_j|$ is diagonal with $p_j(z, z) = 1$. Let $\pi_j : \mathcal{P}_3 / \{\pm 1, \pm i\} \to \{I, X, Y, Z\}$ and $\pi_{j^c} : \mathcal{P}_3 / \{\pm 1, \pm i\} \to \{I, X, Y, Z\}^2$ be the restriction homomorphisms onto qubit $j$ and onto $j^c$, respectively.
- *Case 1: $\ker(\pi_{j^c}|_{W_{\mathrm{stab}}}) = \{I\}$.* Then the four Pauli terms in $Q_x$ have four distinct column indices $\pi_{j^c}(P_0 S_w)$ in $\widetilde{R}_j(Q_x)$, so no two columns interfere and
  $$\widetilde{A}_{j, x} = \frac{1}{4}\sum_{S \in W_{\mathrm{stab}}} |\pi_j(P_0 S)\rangle\langle \pi_j(P_0 S)|$$
  is strictly diagonal in the Pauli basis, equal to the uniform distribution on the coset $C_x := \pi_j(P_0)\cdot \pi_j(W_{\mathrm{stab}})$. The same holds for $\widetilde{A}_{j, y}$ on $C_y := \pi_j(P^{(z)})\cdot C_x$.
- *Case 2: $\ker(\pi_{j^c}|_{W_{\mathrm{stab}}}) \neq \{I\}$.* Because $W_{\mathrm{stab}}$ is abelian and any two distinct non-identity single-qubit Paulis anticommute, $\ker(\pi_{j^c}|_{W_{\mathrm{stab}}})$ has size exactly $2$, say $\{I, S_{w_1}\}$ with $S_{w_1} = \eta_1 (\sigma_j \otimes I_{j^c})$ ($\eta_1 \in \{\pm 1\}$, $\sigma_j \in \{X, Y, Z\}$). Choose $w_2 \in \gamma^\perp \setminus \{0, w_1\}$. Since $S_{w_2}$ and $P_0$ both commute with $S_{w_1}$, we must have $\pi_j(S_{w_2}) \in \{I, \sigma_j\}$ and $\pi_j(P_0) \in \{I, \sigma_j\}$. Thus the four terms of $Q_x$ group into two distinct columns of $\widetilde{R}_j(Q_x)$: $\{P_0, P_0 S_{w_1}\}$ (on column $U_{j^c} := \pi_{j^c}(P_0)$) and $\{P_0 S_{w_2}, P_0 S_{w_1} S_{w_2}\}$ (on column $\pi_{j^c}(P_0 S_{w_2})$). Write $P_0 = \eta_0 (\sigma_j^a \otimes U_{j^c})$ and $S_{w_2} = \eta_2 (\sigma_j^b \otimes T_{j^c})$ ($\eta_0, \eta_2 \in \{\pm 1\}$, $a, b \in \{0, 1\}$), and let $\zeta \in \{\pm 1, \pm i\}$ be the common phase normalizing $U_{j^c} T_{j^c}$ to an unsigned two-qubit Pauli. Then the off-diagonal entry of $\widetilde{A}_{j, x}$ between $|\sigma_j^0\rangle$ and $|\sigma_j^1\rangle$ equals
  $$\frac{1}{4}\bigl(s_\gamma(0)\eta_0 \cdot s_\gamma(w_1)\eta_0\eta_1 + s_\gamma(w_2)\eta_0\eta_2\zeta \cdot \overline{s_\gamma(w_1\oplus w_2)\eta_0\eta_1\eta_2\zeta}\bigr) = \frac{\eta_1}{4}\bigl(s_\gamma(0)s_\gamma(w_1) + s_\gamma(w_2)s_\gamma(w_1\oplus w_2)\bigr) = 0,$$
  because $\prod_{w \in \gamma^\perp} s_\gamma(w) = -1$ by Lemma 1(3)! Hence $\widetilde{A}_{j, x}$ is **again** strictly diagonal and uniform on the $2$-element coset $C_x = \{I, \sigma_j\} = \pi_j(P_0)\pi_j(W_{\mathrm{stab}})$. The identical calculation with $P'_0$ in place of $P_0$ shows $\widetilde{A}_{j, y}$ is strictly diagonal and uniform on $C_y = \pi_j(P^{(z)}) C_x$.

**Step 2: Exact classification of the six single-qubit profiles.**
Since $\pi_j(W_{\mathrm{stab}}) \le \{I, X, Y, Z\} \cong \mathbb{F}_2^2$, its cardinality $|\pi_j(W_{\mathrm{stab}})|$ is $4$, $2$, or $1$:
1. **$|\pi_j(W_{\mathrm{stab}})| = 4$ (Profile 1):** $\widetilde{A}_{j, x} = \widetilde{A}_{j, y} = \frac{1}{4} I_4$, so $p_j(x,x) = p_j(y,y) = p_j(x,y) = p_j(x,z) = p_j(y,z) = \frac{1}{4}$, giving $\Delta_j(z, x) = \Delta_j(z, y) = (1 + \frac{1}{4}) - (\frac{1}{4} + \frac{1}{4}) = \frac{3}{4}$.
2. **$|\pi_j(W_{\mathrm{stab}})| = 2$, say $\pi_j(W_{\mathrm{stab}}) = \{I, \sigma_j\}$:** Then $p_j(x, x) = p_j(y, y) = \frac{1}{2}$, and $C_x, C_y$ are cosets of $\{I, \sigma_j\}$:
   - If $P^{(z)}_j \notin \{I, \sigma_j\}$ (**Profiles 2 & 3**): $C_x$ and $C_y = P^{(z)}_j C_x$ partition $\{I, X, Y, Z\}$, so $p_j(x, y) = 0$ and $P^{(z)}_j$ lies in exactly one of $C_x, C_y$, so $\{p_j(x, z), p_j(y, z)\} = \{\frac{1}{2}, 0\}$. Hence $\{\Delta_j(z, x), \Delta_j(z, y)\} = \{1, \frac{1}{2}\}$.
   - If $P^{(z)}_j \in \{I, \sigma_j\}$: then $C_y = C_x$, so $p_j(x, y) = \frac{1}{2}$:
     - If $P^{(z)}_j \in C_x$ (equivalently $P^{(x)}_j \in \{I, \sigma_j\}$, **Profile 5**): $p_j(x, z) = p_j(y, z) = \frac{1}{2}$, giving $\Delta_j(z, x) = \Delta_j(z, y) = (1 + \frac{1}{2}) - (\frac{1}{2} + \frac{1}{2}) = \frac{1}{2}$.
     - If $P^{(z)}_j \notin C_x$ (equivalently $P^{(x)}_j \notin \{I, \sigma_j\}$, **Profile 4**): $p_j(x, z) = p_j(y, z) = 0$, giving $\Delta_j(z, x) = \Delta_j(z, y) = 0$.
3. **$|\pi_j(W_{\mathrm{stab}})| = 1$, i.e. $\pi_j(W_{\mathrm{stab}}) = \{I\}$ (Profile 6):** Then $W_{\mathrm{stab}}$ is a $4$-element (hence maximal) abelian subgroup of the two-qubit Pauli group on $j^c$. Because $P^{(z)}, P_0, P'_0$ all commute with $W_{\mathrm{stab}}$ yet lie outside $W_{\mathrm{stab}}$, none of them can act as $I$ on qubit $j$; thus $P^{(z)}_j, P^{(x)}_j, P^{(y)}_j$ are the three distinct non-identity Paulis $\{X, Y, Z\}$. Consequently $\widetilde{A}_{j, x}, \widetilde{A}_{j, y}, \widetilde{A}_{j, z}$ are mutually orthogonal rank-$1$ projectors: $p_j(x,x) = p_j(y,y) = p_j(z,z) = 1$, $p_j(x,y) = p_j(x,z) = p_j(y,z) = 0$, giving $\Delta_j(z, x) = \Delta_j(z, y) = 0$.

In particular, $\Delta_j(z, x) \ge 0$ and $\Delta_j(z, y) \ge 0$ for every $j \in \{0, 1, 2\}$, with $\Delta_j = 0$ occurring **only** in Profile 4 or Profile 6, and $\Delta_j \ge \frac{1}{2}$ in Profiles 1, 2, 3, and 5.

**Step 3: Non-productness of the stabilizer group $\mathcal{S} = \langle W_{\mathrm{stab}}, P^{(z)} \rangle$.**
Because $\alpha \notin \gamma^\perp$, the group $\langle \gamma^\perp, \alpha \rangle$ is all of $\mathbb{F}_2^3$, so
$$\mathcal{S} \;:=\; \langle W_{\mathrm{stab}},\, P^{(z)} \rangle \;=\; C_{\mathrm{out}}\, \mathcal{Z}_3\, C_{\mathrm{out}}^\dagger \;=\; M (I_2 \otimes W) \mathcal{Z}_3 (I_2 \otimes W)^\dagger M^\dagger \qquad (\text{mod phase}).$$
Its unique $+1$-stabilizer state is
$$|\Psi\rangle \;:=\; M (I_2 \otimes W) |000\rangle \;=\; M\bigl(|0\rangle \otimes \mathrm{CZ}|++\rangle\bigr) \;=\; \frac{1}{2}\bigl(|v_0\rangle + |v_1\rangle + |v_2\rangle - |v_3\rangle\bigr),$$
where $v_0, v_1, v_2, v_3 \in \mathbb{F}_2^3$ are four distinct basis strings (the image under $M$ of $\{0\} \times \mathbb{F}_2^2$). We claim that $|\Psi\rangle$ is **not** a three-qubit product state, and hence $\mathcal{S} \neq \prod_{j=0}^2 \{I, \sigma_j\}$ for any choice of $\sigma_0, \sigma_1, \sigma_2 \in \{X, Y, Z\}$. Indeed, if $|\Psi\rangle = |\phi_0\rangle \otimes |\phi_1\rangle \otimes |\phi_2\rangle$ were a product state with $4$ nonzero computational-basis amplitudes, then two factors would have support $\{0, 1\}$ and one would have support of size $1$; writing the nonzero entries on the two size-$2$ coordinates as $\psi_{ab} = \alpha_a \beta_b$ ($a, b \in \{0,1\}$) forces $\psi_{00}\psi_{11} = \psi_{01}\psi_{10}$, contradicting the fact that the four nonzero amplitudes of $|\Psi\rangle$ are $+\frac{1}{2}, +\frac{1}{2}, +\frac{1}{2}, -\frac{1}{2}$ (so the product of any two has opposite sign to the product of the remaining two).

**Step 4: Proof that $\sum_{j=0}^2 \Delta_j(z, x) \ge \frac{3}{2}$ and $\sum_{j=0}^2 \Delta_j(z, y) \ge \frac{3}{2}$.**
- If no output qubit $j \in \{0,1,2\}$ has $\Delta_j = 0$, then every $j$ has $\Delta_j \ge \frac{1}{2}$, so $\sum_{j=0}^2 \Delta_j \ge \frac{3}{2}$.
- Suppose some qubit (without loss of generality $j = 0$) is in **Profile 6** ($\pi_0(W_{\mathrm{stab}}) = \{I\}$). Then $W_{\mathrm{stab}}$ is a $4$-element abelian subgroup on $\{1, 2\}$. Note that $|\pi_1(W_{\mathrm{stab}})|$ and $|\pi_2(W_{\mathrm{stab}})|$ cannot be $(2, 4)$ or $(4, 2)$ (since two generators whose projections on one qubit generate $\{I, X, Y, Z\}$ anticommute on that qubit, so to commute overall they must also anticommute on the remaining qubit). Neither can be $1$ (a $4$-element abelian group cannot be supported on one qubit). Thus $(|\pi_1(W_{\mathrm{stab}})|, |\pi_2(W_{\mathrm{stab}})|) \in \{(2, 2), (4, 4)\}$. If $(2, 2)$, then $W_{\mathrm{stab}} = \{I\} \times \{I, \sigma_1\} \times \{I, \sigma_2\}$ contains both $I \otimes \sigma_1 \otimes I$ and $I \otimes I \otimes \sigma_2$; since $P^{(z)}$ commutes with both, $P^{(z)}_1 \in \{I, \sigma_1\}$ and $P^{(z)}_2 \in \{I, \sigma_2\}$, forcing $\mathcal{S} = \prod_{j=0}^2 \{I, \sigma_j\}$ (with $\sigma_0 = P^{(z)}_0 \neq I$), contradicting Step 3! Therefore $(|\pi_1(W_{\mathrm{stab}})|, |\pi_2(W_{\mathrm{stab}})|) = (4, 4)$, so both $j = 1$ and $j = 2$ are in Profile 1 ($\Delta_1 = \Delta_2 = \frac{3}{4}$), yielding $\sum_{j=0}^2 \Delta_j = 0 + \frac{3}{4} + \frac{3}{4} = \frac{3}{2}$.
- Suppose instead some qubit (without loss of generality $j = 0$) is in **Profile 4**: $\pi_0(W_{\mathrm{stab}}) = \{I, \sigma_0\}$, $P^{(z)}_0 \in \{I, \sigma_0\}$ (so $\pi_0(\mathcal{S}) = \{I, \sigma_0\}$), and $P^{(x)}_0 \notin \{I, \sigma_0\}$.
  1. Neither $j = 1$ nor $j = 2$ can be Profile 6 (already handled above, which forces both other qubits to be Profile 1).
  2. Neither $j = 1$ nor $j = 2$ can satisfy $|\pi_j(\mathcal{S})| = 2$ (which excludes **both** Profile 4 and Profile 5). Indeed, if say $\pi_1(\mathcal{S}) = \{I, \sigma_1\}$, then $|\pi_{01}(\mathcal{S})| \le |\{I, \sigma_0\} \times \{I, \sigma_1\}| = 4$. Since $|\mathcal{S}| = 8$, the kernel $\ker(\pi_{01}|_{\mathcal{S}})$ has size $\ge 8/4 = 2$, so $\mathcal{S}$ contains a weight-$1$ element $I \otimes I \otimes \sigma_2$ ($\sigma_2 \neq I$). Because $\mathcal{S}$ is abelian, every element of $\mathcal{S}$ commutes with $I \otimes I \otimes \sigma_2$, forcing $\pi_2(\mathcal{S}) \subseteq \{I, \sigma_2\}$, hence $\mathcal{S} \subseteq \prod_{k=0}^2 \{I, \sigma_k\}$ and by cardinality equality $\mathcal{S} = \prod_{k=0}^2 \{I, \sigma_k\}$, contradicting Step 3!
  3. Therefore each of $j = 1, 2$ must be either Profile 1 ($|\pi_j(W_{\mathrm{stab}})| = 4$) or Profile 2/3 ($|\pi_j(W_{\mathrm{stab}})| = 2$ and $P^{(z)}_j \notin \pi_j(W_{\mathrm{stab}})$).
  4. The triple $(|\pi_0(W_{\mathrm{stab}})|, |\pi_1(W_{\mathrm{stab}})|, |\pi_2(W_{\mathrm{stab}})|)$ cannot be $(2, 4, 2)$ or $(2, 2, 4)$: if only one qubit $j$ had $|\pi_j(W_{\mathrm{stab}})| = 4$, two generators of $W_{\mathrm{stab}}$ would anticommute on that single qubit while commuting on the other two (where $|\pi_k(W_{\mathrm{stab}})| = 2$), contradicting that $W_{\mathrm{stab}}$ is abelian.
  5. Finally, both $j = 1$ and $j = 2$ cannot be Profile 2/3 simultaneously: if $|\pi_k(W_{\mathrm{stab}})| = 2$ for all $k \in \{0, 1, 2\}$ with $P^{(z)}_0 \in \{I, \sigma_0\}$ while $P^{(z)}_1 \notin \{I, \sigma_1\}$ and $P^{(z)}_2 \notin \{I, \sigma_2\}$, then commutativity $[S, P^{(z)}] = 0$ forces every $S \in W_{\mathrm{stab}}$ to satisfy $S_1 = I \iff S_2 = I$. Among the $8$ elements of $\prod_{k=0}^2 \{I, \sigma_k\}$, only four satisfy $S_1 = I \iff S_2 = I$, forcing $W_{\mathrm{stab}} = \{I, \sigma_0 I I, I \sigma_1 \sigma_2, \sigma_0 \sigma_1 \sigma_2\}$. In particular $\sigma_0 \otimes I \otimes I \in W_{\mathrm{stab}}$, which commutes with $P_0$ and forces $P^{(x)}_0 \in \{I, \sigma_0\}$, contradicting Profile 4!
  6. Hence the only possibility is that **both** $j = 1$ and $j = 2$ are in Profile 1 ($\Delta_1 = \Delta_2 = \frac{3}{4}$), giving $\sum_{j=0}^2 \Delta_j = 0 + \frac{3}{4} + \frac{3}{4} = \frac{3}{2}$.

Dividing by $3$ in (9) establishes $\lambda_z - \max(\lambda_x, \lambda_y) \ge \frac{1}{2}$ in every case. $\square$

---

## 4. Exact Recovery of $(s|_{\mathcal{T}}, u_L|_{\mathcal{T}}, \beta_L, A_{\mathcal{T}})$

### Lemma 4 (Deterministic Layerwise Identification of $u_{t-1}|_{b_t}$)

Suppose $0 < \theta < \pi/8$. For every layer $t \in \{1, \dots, L\}$, let $H_{t-1, i} = \epsilon_{t-1, i} U_{t-1, (b_t)_i} Z U_{t-1, (b_t)_i}^\dagger$ ($\epsilon_{t-1, i} \in \{\pm 1\}$, $i \in \{0, 1, 2\}$) be the three input $Z$-axes recovered from $G_t$ via Lemmas 2–3. For each $v \in \mathbb{F}_2^3 \setminus \{0\}$, define
$$Q_t(v) \;:=\; G_t \left(\bigotimes_{i=0}^2 H_{t-1, i}^{v_i}\right) G_t^\dagger.$$
Then:
1. Every $Q_t(v)$ is an exact rank-$1$ tensor product $Q_t(v) = \gamma_t(v) \bigotimes_{j=0}^2 O_{t, j}(v)$ ($\gamma_t(v) \in \{\pm 1\}$), where each $O_{t, j}(v)$ is either $I_2$ or one of $\pm U_{t, (b_t)_j} \sigma_a U_{t, (b_t)_j}^\dagger$ ($a \in \{1, 2, 3\}$).
2. $Q_t(v)$ is a pure $Z$-product in the output frame $U_t|_{b_t}$ (i.e., every non-identity factor $O_{t, j}(v)$ equals $\pm U_{t, (b_t)_j} Z U_{t, (b_t)_j}^\dagger$) **if and only if** $v = u_{t-1}|_{b_t}$. For all six $v \neq u_{t-1}|_{b_t}$, at least one factor $O_{t, j}(v)$ equals $\pm U_{t, (b_t)_j} X U_{t, (b_t)_j}^\dagger$ or $\pm U_{t, (b_t)_j} Y U_{t, (b_t)_j}^\dagger$.
3. For each output position $j \in \{0, 1, 2\}$ of layer $t$ (global qubit $q = (b_t)_j$), define the public reference output axis
   $$\widetilde{H}_{t, j} \;:=\; \begin{cases} H_{t'-1, j'} & \text{if } q \text{ is next touched at layer } t' > t \text{ in local slot } j', \\ M_q Z M_q^\dagger & \text{if } t \text{ is the last layer touching } q, \end{cases}$$
   and define the alignment score
   $$\mathrm{score}_t(v) \;:=\; \min_{\substack{j \in \{0,1,2\} \\ O_{t, j}(v) \neq I_2}} \left|\frac{1}{2}\operatorname{tr}\!\bigl(O_{t, j}(v)\, \widetilde{H}_{t, j}\bigr)\right|. \tag{10}$$
   Then deterministically, for every circuit instance and every layer $t \in \{1, \dots, L\}$,
   $$\mathrm{score}_t(u_{t-1}|_{b_t}) \;\ge\; \cos(2\theta) \;>\; \frac{1}{\sqrt{2}} \;>\; \sin(2\theta) \;\ge\; \max_{v \neq u_{t-1}|_{b_t}} \mathrm{score}_t(v). \tag{11}$$

**Proof.**

*Parts 1 & 2.* By Lemma 1(2), $Q_t(v) = \pm (U_t|_{b_t} X^{c_t}) M (I_2 \otimes W) \mathrm{CCZ} (L_u Z^v L_u^\dagger) \mathrm{CCZ} (I_2 \otimes W)^\dagger M^\dagger (U_t|_{b_t} X^{c_t})^\dagger$. Because $L_u$ is a linear permutation, $L_u Z^v L_u^\dagger = Z^{v'}$ where $v' = (L_u^{-1})^T v \in \mathbb{F}_2^3 \setminus \{0\}$. Since $\mathrm{CCZ}$ commutes with $Z^{v'}$ and $M (I_2 \otimes W)$ is Clifford, $Q_t(v)$ is a single signed Pauli product in the frame $U_t|_{b_t}$, proving Part 1.

Next, by definition of $L_u$ ($|x\rangle \mapsto |\langle u, x\rangle, x_a, x_b\rangle$), we have $L_u^\dagger (Z \otimes I_2 \otimes I_2) L_u = Z^u$, so $v' = (1, 0, 0)$ if and only if $v = u = u_{t-1}|_{b_t}$.
- When $v = u$: $(I_2 \otimes W) (Z \otimes I_2 \otimes I_2) (I_2 \otimes W)^\dagger = Z \otimes I_2 \otimes I_2$, and conjugating by the linear permutation $M = K_t L_u^\dagger \in GL(3, \mathbb{F}_2)$ gives $Z^{u_t|_{b_t}}$, a pure $Z$-Pauli (nonzero since $K_t$ is invertible).
- When $v \neq u$: $v' = (v'_0, v'_1, v'_2)$ has $(v'_1, v'_2) \neq (0, 0)$. By (2), $(I_2 \otimes W) Z^{v'} (I_2 \otimes W)^\dagger$ is $Z^{v'_0}$ on qubit $0$ tensored with one of $X \otimes Z$, $Z \otimes X$, or $Y \otimes Y$ on qubits $(1, 2)$; in all three cases its $X$-exponent vector $a_X \in \mathbb{F}_2^3$ is **nonzero**. Because $M \in GL(3, \mathbb{F}_2)$ acts on Pauli exponent pairs by $(a_X, a_Z) \mapsto (M a_X, (M^{-1})^T a_Z)$ and $M$ is invertible, $M a_X \neq 0$, so $M(I_2 \otimes W) Z^{v'} (I_2 \otimes W)^\dagger M^\dagger$ has at least one $X$ or $Y$ tensor factor. Finally $X^{c_t}$ only changes signs of Paulis, proving Part 2.

*Part 3.* For every $q = (b_t)_j$:
- If $q$ is touched again at $t' > t$, then $U_{t'-1, q} = U_{t, q}$, so $\widetilde{H}_{t, j} = \pm U_{t, q} Z U_{t, q}^\dagger$. Thus $\bigl|\frac{1}{2}\operatorname{tr}(O_{t, j}(v)\widetilde{H}_{t, j})\bigr|$ equals $1$ if $O_{t, j}(v) = \pm U_{t, q} Z U_{t, q}^\dagger$ and $0$ if $O_{t, j}(v) \in \{\pm U_{t, q} X U_{t, q}^\dagger, \pm U_{t, q} Y U_{t, q}^\dagger\}$.
- If $t$ is the last layer touching $q$, then $U_{t, q} = U_{L, q}$ and $\widetilde{H}_{t, j} = U_{L, q} (\Omega_q Z \Omega_q^\dagger) U_{L, q}^\dagger$. Because $\Omega_q Z \Omega_q^\dagger$ is a traceless Hermitian unitary with Bloch vector of $Z$-component $a_q = 1 - 2\sin^2\theta(1 - n_{q, z}^2) \in [\cos(2\theta), 1]$, its overlap with $U_{L, q} Z U_{L, q}^\dagger$ has modulus $a_q \ge \cos(2\theta)$, while its overlap with any traceless Hermitian unitary orthogonal to $U_{L, q} Z U_{L, q}^\dagger$ (in particular $U_{L, q} X U_{L, q}^\dagger$ or $U_{L, q} Y U_{L, q}^\dagger$) has modulus at most $\sqrt{1 - a_q^2} \le \sin(2\theta)$.

Combining both cases with Part 2 gives $\mathrm{score}_t(u_{t-1}|_{b_t}) \ge \min(1, \cos(2\theta)) = \cos(2\theta)$ and $\mathrm{score}_t(v) \le \max(0, \sin(2\theta)) = \sin(2\theta)$ for all $v \neq u_{t-1}|_{b_t}$. For $0 < \theta < \pi/8$ we have $0 < 2\theta < \pi/4$, so $\cos(2\theta) > \frac{1}{\sqrt{2}} > \sin(2\theta)$. $\square$

---

### Lemma 5 (Exact Recovery of $s|_{\mathcal{T}}$, $u_L|_{\mathcal{T}}$, $\beta_L$, and $A_{\mathcal{T}}$)

Let $0 < \theta < \pi/8$. Using the recovered local parities $v_t^* = u_{t-1}|_{b_t}$ ($t = 1, \dots, L$) from Lemma 4:
1. For every touched qubit $q \in \mathcal{T}$, letting $t_{\mathrm{first}}(q) := \min\{t : q \in b_t\}$ and letting $j_q$ be the slot of $q$ in $b_{t_{\mathrm{first}}(q)}$, we have $s_q = (v_{t_{\mathrm{first}}(q)}^*)_{j_q}$ identically.
2. Defining $W_0 := Z^{s|_{\mathcal{T}}} \otimes I_{\mathcal{U}}$ and iteratively $W_t := G_t W_{t-1} G_t^\dagger$ for $t = 1, \dots, L$, each $W_t$ is an exact rank-$1$ tensor product
   $$W_t \;=\; (-1)^{\beta_t} \left(\bigotimes_{q \in \mathcal{T}} U_{t, q} Z^{(u_t)_q} U_{t, q}^\dagger\right) \otimes I_{\mathcal{U}} \;=\; \alpha_t \left(\bigotimes_{q \in \mathcal{T}} O_{t, q}\right) \otimes I_{\mathcal{U}}, \tag{12}$$
   which can be propagated forward in $O(1)$ operations per layer ($O(L)$ total) while maintaining $\alpha_t \in \{\pm 1\}$ and single-qubit Hermitian unitaries $O_{t, q}$ (either $I_2$ or traceless with $\operatorname{tr}(O_{t, q}^2) = 2$).
3. At $t = L$, $(u_L)_q = 0 \iff |\operatorname{tr}(O_{L, q})| = 2$ and $(u_L)_q = 1 \iff \operatorname{tr}(O_{L, q}) = 0$ for every $q \in \mathcal{T}$ (with $u_L|_{\mathcal{T}} \neq 0$). Setting
   $$d_q \;:=\; \begin{cases} \frac{1}{2}\operatorname{tr}(O_{L, q}) \in \{\pm 1\} & \text{if } (u_L)_q = 0, \\ \frac{1}{2}\operatorname{tr}\!\bigl(O_{L, q}\, M_q Z M_q^\dagger\bigr) & \text{if } (u_L)_q = 1, \end{cases} \tag{13}$$
   we have
   $$\alpha_L \prod_{q \in \mathcal{T}} d_q \;=\; (-1)^{\beta_L} A_{\mathcal{T}}, \qquad A_{\mathcal{T}} \;:=\; \prod_{\substack{q \in \mathcal{T} \\ (u_L)_q = 1}} a_q \;>\; 0, \tag{14}$$
   uniquely recovering $\beta_L = \mathbf{1}\bigl[\alpha_L \prod_{q \in \mathcal{T}} d_q < 0\bigr]$ and $A_{\mathcal{T}} = \bigl|\alpha_L \prod_{q \in \mathcal{T}} d_q\bigr|$.

**Proof.**

*Part 1.* Because $u_t = u_{t-1}$ outside $b_t$, qubit $q$ retains its initial parity bit $s_q = (u_0)_q$ until its first layer $t_{\mathrm{first}}(q)$, so $(u_{t_{\mathrm{first}}(q)-1})_q = s_q$.

*Part 2.* Every gate $G_t$ acts as the identity on $\mathcal{U}$, so $C = G_L \cdots G_1$ commutes with $Z^{s|_{\mathcal{U}}}$, while $U_{t, q} = I_2$ and $(u_t)_q = s_q$ for all $q \in \mathcal{U}$ and all $t$. Multiplying the exact global relation $G_t \cdots G_1 Z^s G_1^\dagger \cdots G_t^\dagger = (-1)^{\beta_t} U_t Z^{u_t} U_t^\dagger$ on both sides by $Z^{s|_{\mathcal{U}}}$ cancels the $\mathcal{U}$ factor identically, yielding (12). At each layer $t$, only the three qubits of $b_t \subseteq \mathcal{T}$ are acted on by $G_t$, so we form the $8 \times 8$ Hermitian unitary $K_t^{\mathrm{op}} = G_t (\bigotimes_{i=0}^2 O_{t-1, (b_t)_i}) G_t^\dagger$, factor its rank-$1$ tensor product via three $4 \times 16$ SVDs into normalized single-qubit Hermitian unitaries $O_{t, (b_t)_i}$, extract the exact sign $\gamma_t = \frac{1}{8}\operatorname{tr}\bigl(K_t^{\mathrm{op}} \bigotimes_{i=0}^2 O_{t, (b_t)_i}\bigr) \in \{\pm 1\}$, and update $\alpha_t = \alpha_{t-1} \gamma_t$.

*Part 3.* Comparing the two representations in (12) at $t = L$, each $O_{L, q}$ satisfies $O_{L, q} = \epsilon_q U_{L, q} Z^{(u_L)_q} U_{L, q}^\dagger$ for some sign $\epsilon_q \in \{\pm 1\}$ with $\alpha_L \prod_{q \in \mathcal{T}} \epsilon_q = (-1)^{\beta_L}$. Clearly $|\operatorname{tr}(O_{L, q})| = 2$ if $(u_L)_q = 0$ and $\operatorname{tr}(O_{L, q}) = 0$ if $(u_L)_q = 1$. When $(u_L)_q = 0$, $d_q = \epsilon_q$; when $(u_L)_q = 1$,
$$d_q = \frac{\epsilon_q}{2}\operatorname{tr}\!\bigl(U_{L, q} Z U_{L, q}^\dagger \cdot U_{L, q} \Omega_q Z \Omega_q^\dagger U_{L, q}^\dagger\bigr) = \frac{\epsilon_q}{2}\operatorname{tr}\!\bigl(Z \Omega_q Z \Omega_q^\dagger\bigr) = \epsilon_q a_q.$$
Multiplying over $q \in \mathcal{T}$ yields (14). Since $0 < \theta < \pi/8 < \pi/4$, every $a_q \ge \cos(2\theta) > 0$, so $A_{\mathcal{T}} > 0$; therefore the sign and magnitude of $\alpha_L \prod_{q \in \mathcal{T}} d_q$ uniquely determine $\beta_L$ and $A_{\mathcal{T}}$. $\square$

---

## 5. Polynomial-Time Classical Server and Main Refutation Theorem

### Algorithm $\mathcal{A}$ (Classical Decompiling Server)

- **Input:** Public circuit $\{G_t, b_t\}_{t=1}^L$ and public measurement basis $M = \bigotimes_{q=1}^n M_q$.
- **Preprocessing (once per circuit, $O(L)$ arithmetic operations):**
  1. For each $t = 1, \dots, L$ and $i \in \{0, 1, 2\}$, compute $M_1^{(i)}(G_t)$ via (6), take its top unit eigenvector $\vec r_{t-1, i}$, and set $H_{t-1, i} = \vec r_{t-1, i} \cdot \vec \sigma$.
  2. For each $t = 1, \dots, L$, construct the reference axes $\widetilde{H}_{t, j}$ and identify $v_t^* = \arg\max_{v \in \mathbb{F}_2^3 \setminus \{0\}} \mathrm{score}_t(v)$ via (10).
  3. Reconstruct $\mathcal{T} = \bigcup_{t=1}^L b_t$, $\mathcal{U} = \{1, \dots, n\} \setminus \mathcal{T}$, and $s|_{\mathcal{T}}$ from $v_t^*$ (Lemma 5(1)).
  4. Forward-propagate $W_0 = Z^{s|_{\mathcal{T}}} \otimes I_{\mathcal{U}}$ through $G_1, \dots, G_L$ to extract $u_L|_{\mathcal{T}} \neq 0$, $\beta_L \in \{0, 1\}$, and $A_{\mathcal{T}} \in (0, 1]$ via (12)–(14). Pick any pivot qubit $q^* \in \mathcal{T}$ with $(u_L)_{q^*} = 1$.
- **Online round response (for each challenge $x_r \in \{0, 1\}^n$, $O(n)$ operations):**
  1. **Touched qubits $\mathcal{T}$:** Compute $b_{r, \mathcal{T}} = \langle s|_{\mathcal{T}}, x_r|_{\mathcal{T}}\rangle \oplus \beta_L \in \{0, 1\}$. Sample $\eta_r \in \{0, 1\}$ with $\Pr[\eta_r = 0] = (1 + A_{\mathcal{T}})/2$ and $\Pr[\eta_r = 1] = (1 - A_{\mathcal{T}})/2$. Sample $y_{r, q} \sim \mathrm{Unif}\{0, 1\}$ independently for all $q \in \mathcal{T} \setminus \{q^*\}$, and set $y_{r, q^*}$ uniquely so that $\langle u_L|_{\mathcal{T}}, y_r|_{\mathcal{T}}\rangle = b_{r, \mathcal{T}} \oplus \eta_r$.
  2. **Untouched qubits $\mathcal{U}$ (if any):** Independently for each $q \in \mathcal{U}$, sample $y_{r, q} \in \{0, 1\}$ from the exact single-qubit Born distribution
     $$p_q(y_{r, q} \mid x_{r, q}) \;:=\; \bigl|\langle y_{r, q} | M_q^\dagger | x_{r, q} \rangle\bigr|^2. \tag{15}$$
  3. Return $y_r \in \{0, 1\}^n$.

---

### Theorem 1 (Exact Classical Refutation of Agreement-Only Soundness)

For every even $n \ge 6$ with $0 < \theta < \pi/8$ (in particular, for all sufficiently large $n$ when $\theta = \Theta(1/\sqrt{n})$), every $L = \Theta(n)$, every $R = \mathrm{poly}(n)$, every $\tau > 0$, and every valid hidden-parity concordant circuit instance:
1. Algorithm $\mathcal{A}$ runs in classical time $O(L + R n) = O(R n) = \mathrm{poly}(n)$ (using only the public data $\{G_t, b_t\}_{t=1}^L$ and $M$).
2. Conditioned on any circuit instance and any challenge sequence $(x_1, \dots, x_R)$, the agreement signs $g_r = (-1)^{\langle s, x_r\rangle + \langle u_L, y_r\rangle + \beta_L}$ produced by Algorithm $\mathcal{A}$ are **independent $\pm 1$ random variables with exact mean $A$**, identically distributed to those of the honest quantum device.
3. Consequently, for every fixed $\tau > 0$,
   $$\Pr\bigl[\mathcal{A}\text{ accepted by the agreement test}\bigr] \;=\; \Pr\bigl[\text{Honest quantum device accepted by the agreement test}\bigr],$$
   so the acceptance-probability gap is **identically zero** (and no positive constant gap persists as $n \to \infty$).
4. **Finite-precision stability:** If the public unitaries $\{G_t\}$ and $\{M_q\}$ are provided to additive operator-norm accuracy $\varepsilon$, then for all $\varepsilon \le c / L$ (with a universal constant $c > 0$) all discrete quantities $(s|_{\mathcal{T}}, u_L|_{\mathcal{T}}, \beta_L)$ are recovered with **zero error**, $|A_{\mathcal{T}}^{\mathrm{est}} - A_{\mathcal{T}}| = O(n L \varepsilon)$, and the total variation distance between $\mathcal{A}$'s and the honest quantum device's distributions of $\hat S$ is $O(R n L \varepsilon)$ (negligible for any $\varepsilon = 2^{-\omega(\log n)}$, i.e., polynomial bit-length gate descriptions).

**Proof.**

*Part 1.* Preprocessing evaluates $3L$ matrices $M_1^{(i)}$ of size $3 \times 3$, $7L$ three-qubit conjugations and $4 \times 16$ SVDs in Lemma 4, and $L$ three-qubit conjugations and SVDs in Lemma 5—all constant-dimension operations, totaling $O(L)$ arithmetic steps. Each challenge round computes one inner product over $\mathcal{T}$, samples $|\mathcal{T}|$ bits, and evaluates $|\mathcal{U}|$ two-by-two amplitudes, totaling $O(n)$ operations per round and $O(L + R n)$ overall.

*Part 2 & 3.* By Lemmas 2–5, Algorithm $\mathcal{A}$ recovers $s|_{\mathcal{T}}$, $u_L|_{\mathcal{T}} \neq 0$, $\beta_L$, and $A_{\mathcal{T}}$ exactly. In each round $r$, factor $g_r = g_{r, \mathcal{T}} \cdot g_{r, \mathcal{U}}$, where
$$g_{r, \mathcal{T}} := (-1)^{\langle s|_{\mathcal{T}}, x_r|_{\mathcal{T}}\rangle + \langle u_L|_{\mathcal{T}}, y_r|_{\mathcal{T}}\rangle + \beta_L}, \qquad g_{r, \mathcal{U}} := \prod_{q \in \mathcal{U}} (-1)^{s_q x_{r, q} + (u_L)_q y_{r, q}}.$$
- By construction of $y_r|_{\mathcal{T}}$, we have $g_{r, \mathcal{T}} = (-1)^{\eta_r}$, which is independent of $x_r$ and satisfies $\mathbb{E}[g_{r, \mathcal{T}}] = A_{\mathcal{T}}$.
- On every untouched qubit $q \in \mathcal{U}$, we have $U_{L, q} = U_{0, q} = I_2$ (so $M_q = \Omega_q$) and $(u_L)_q = s_q$. If $s_q = 0$, qubit $q$ contributes $+1$ identically. If $s_q = 1$, sampling $y_{r, q}$ from (15) gives
  $$\mathbb{E}\bigl[(-1)^{x_{r, q} \oplus y_{r, q}} \mid x_{r, q}\bigr] = (-1)^{x_{r, q}} \sum_{y \in \{0,1\}} (-1)^y |\langle y | \Omega_q^\dagger | x_{r, q} \rangle|^2 = (-1)^{x_{r, q}} \langle x_{r, q} | \Omega_q Z \Omega_q^\dagger | x_{r, q} \rangle = a_q,$$
  because $\Omega_q Z \Omega_q^\dagger$ is traceless with diagonal entries $(a_q, -a_q)$ (since $\langle 0 | \Omega_q Z \Omega_q^\dagger | 0\rangle = \langle 0 | \Omega_q^\dagger Z \Omega_q | 0\rangle = a_q$ by $\Omega_q(-\theta) = \Omega_q(\theta)^\dagger$ and the fact that $\langle 0 | [\hat n_q \cdot \vec{\sigma}, Z] | 0\rangle = 0$).
- Since $\eta_r$ and $\{y_{r, q}\}_{q \in \mathcal{U}}$ are sampled independently of one another and across rounds, $g_1, \dots, g_R$ are independent $\pm 1$ variables with exact conditional mean
  $$\mathbb{E}[g_r \mid x_r] \;=\; A_{\mathcal{T}} \prod_{\substack{q \in \mathcal{U} \\ (u_L)_q = 1}} a_q \;=\; A.$$
  Because a $\pm 1$-valued random variable's law is uniquely determined by its mean, $(g_1, \dots, g_R)$ has the exact same joint distribution as for the honest quantum device (Proposition 3 of `arXiv:2610.08185v3`), giving identical acceptance probabilities.

*Part 4.* Because $M_1^{(i)}(G)$ is a smooth degree-$4$ polynomial in $G$ with universal spectral gap $\ge \frac{1}{2}$ (Lemma 3), the Davis–Kahan $\sin\Theta$ theorem implies $\|\hat H_{t-1, i} - H_{t-1, i}\|_F = O(\varepsilon)$. Because the score margin in (11) is $\cos(2\theta) - \sin(2\theta) = 1 - O(1/\sqrt{n}) = \Omega(1)$, every discrete bit vector $v_t^*$—and hence $s|_{\mathcal{T}}$—is recovered without error for $\varepsilon$ below a positive constant. In Lemma 5, each layer's $4 \times 16$ matricization of $K_t^{\mathrm{op}}$ has singular values $(\sqrt{8}, 0, 0, 0)$ (gap $\sqrt{8}$), and normalizing each single-qubit factor back onto the unit Bloch sphere yields additive error $O(L \varepsilon)$ on each $O_{L, q}$ after $L$ layers. For $L \varepsilon \ll 1$, $|\operatorname{tr}(O_{L, q})|$ (gap $2$) recovers $u_L|_{\mathcal{T}}$ with zero error, each $d_q$ incurs error $O(L \varepsilon)$ (so $\prod_{q \in \mathcal{T}} d_q$ incurs error $O(n L \varepsilon)$, preserving the sign $(-1)^{\beta_L}$ since $A$ is bounded away from $0$), and each per-round Bernoulli parameter $(1 + A_{\mathcal{T}})/2$ and untouched-qubit Born probability incurs error $O(n L \varepsilon)$. Summing TV distance across $R$ independent rounds gives $O(R n L \varepsilon)$. $\square$

---

## 6. Corollaries and Extensions

### Corollary 1 (Super-Honest Acceptance Probability $1$ when $\mathcal{U} = \emptyset$)

Whenever every qubit is touched by at least one gate ($\mathcal{U} = \emptyset$, directly verifiable by the server from $\{b_t\}_{t=1}^L$), Algorithm $\mathcal{A}$ recovers $A = A_{\mathcal{T}}$ directly. Replacing the i.i.d. sampling of $\eta_r$ by the deterministic online discrepancy rule
$$\eta_r \;:=\; \mathbf{1}\!\left[\sum_{k=1}^{r-1} (-1)^{\eta_k} \ge r A\right] \qquad (r = 1, 2, \dots)$$
maintains $\bigl|\sum_{k=1}^r (-1)^{\eta_k} - r A\bigr| \le 1$ by induction on $r$ (without requiring $R$ to be known in advance). Thus $|\hat S - A| \le 1/R$, and the server is accepted with **probability $1$** whenever $1/R \le \tau \sqrt{(1 - A^2)/R}$, i.e., for all $R \ge \lceil 1 / (\tau^2(1 - A^2)) \rceil$, strictly exceeding the honest quantum acceptance probability $\approx \operatorname{erf}(\tau/\sqrt{2}) < 1$. $\square$

### Corollary 2 (Simultaneous Pass on the Full Two-Test Protocol of `arXiv:2610.08185`)

For the i.i.d. server Algorithm $\mathcal{A}$ (with arbitrary $\mathcal{U}$, empty or non-empty) and any bias $0 < \lambda \le 1$, its conditional response distribution factors as
$$p_{\mathcal{A}}(y \mid x) \;=\; \frac{1 + A_{\mathcal{T}}(-1)^{\langle s|_{\mathcal{T}}, x|_{\mathcal{T}}\rangle + \langle u_L|_{\mathcal{T}}, y|_{\mathcal{T}}\rangle + \beta_L}}{2^{|\mathcal{T}|}} \prod_{q \in \mathcal{U}} \bigl|\langle y_q | \Omega_q^\dagger | x_q \rangle\bigr|^2.$$
Averaging over uniform $x$ with secret weights $w(x) = 1 + \lambda(-1)^{\langle s, x\rangle}$ yields
$$\tilde p(y) := \frac{1}{2^n}\sum_{x \in \{0,1\}^n} w(x)\, p_{\mathcal{A}}(y \mid x) = \frac{1}{2^n}\Bigl[1 + \lambda A\, (-1)^{\langle u_L, y\rangle + \beta_L}\Bigr] = p_\lambda(y),$$
and $m_2(y) := \frac{1}{2^n}\sum_x w(x)^2 p_{\mathcal{A}}(y \mid x) = [1 + \lambda^2 + 2\lambda A (-1)^{\langle u_L, y\rangle + \beta_L}]/2^n$, because on each untouched qubit $q \in \mathcal{U}$, $\frac{1}{2}\sum_{x_q} |\langle y_q | \Omega_q^\dagger | x_q\rangle|^2 = \frac{1}{2}$ and $\frac{1}{2}\sum_{x_q} (-1)^{x_q} |\langle y_q | \Omega_q^\dagger | x_q\rangle|^2 = \frac{1}{2}\langle y_q | \Omega_q^\dagger Z \Omega_q | y_q\rangle = \frac{1}{2} a_q (-1)^{y_q}$. By Proposition 4 and Appendix F of `arXiv:2610.08185v3`, Algorithm $\mathcal{A}$ therefore matches **both** the exact honest agreement distribution and the exact honest mean ($0$) and variance ($\sigma_Z^2$) of the weighted collision statistic $Z_w$. In particular, the explicit Appendix C construction of `arXiv:2610.08185v3` does **not** satisfy Definition 4 (*Hidden secret*) of that paper. $\square$

### Remark (Invariance Under Bit-Endianness and Coset-Swapping Conventions)

Reversing the bit-endianness of the lexicographic ordering conjugates $B_t$ by the qubit-reversal matrix $S_{\mathrm{rev}} \in GL(3, \mathbb{F}_2)$, which merely replaces $L_u$ by $L'_u \in GL(3, \mathbb{F}_2)$ in (3). Swapping the roles of the even and odd cosets conjugates $(I_2 \otimes W)\mathrm{CCZ}$ by $X \otimes I_2 \otimes I_2$, which multiplies $\mathrm{CCZ}$ by $I_2 \otimes \mathrm{CZ}$ (a real orthogonal two-qubit Clifford absorbed into $I_2 \otimes W$). All lemmas and theorems above hold verbatim under either convention.

---

## 7. Independent Numerical Verification Summary

The standalone script `verify_all.py` (with full recorded output in `verification_output.txt`) independently checks every step of the proof:

1. **Test 1 (Exact factorization & $\mathrm{CCZ}$ support):** Confirms $W = \mathrm{CZ}(H \otimes H)$ and $B_t = L_u^\dagger (I_2 \otimes W)\mathrm{CCZ} L_u$ to max error $0.00 \times 10^0$ for all $7$ nonzero $u \in \mathbb{F}_2^3$, and verifies (5) for all $7$ nonzero $\gamma \in \mathbb{F}_2^3$.
2. **Test 2 (Exhaustive spectral-gap check):** Evaluates $M_1^{(i)}(K_t B_t)$ over all $7 \times 168 \times 3 = 3{,}528$ configurations $(u, K_t, i)$, confirming max off-diagonal entry $6.11 \times 10^{-49}$, exact sharp minimum spectral gap $\lambda_z - \max(\lambda_x, \lambda_y) = 0.500000$, and $SO(3)$-covariance / $U(2)^{\otimes 3}$-invariance / $c_t$-invariance to $9.10 \times 10^{-15}$.
3. **Test 3 (Exhaustive sector-parity separation):** Confirms over all $7 \times 168 = 1{,}176$ pairs $(u, K_t)$ that $K_t B_t Z^v B_t^\dagger K_t^\dagger$ is always a single Pauli product and is a pure $Z$-Pauli if and only if $v = u$.
4. **Test 4 (Exact $2^n$-statevector honest quantum vs classical decompiler):** Compares full $2^n$-amplitude quantum statevector simulation against Algorithm $\mathcal{A}$ at $(n, L, |\mathcal{U}|) \in \{(6, 24, 0), (8, 32, 0), (8, 24, 2)\}$, verifying exact agreement visibility $A$ and exact weighted output distribution $\mathrm{TV}(\tilde p_{\mathcal{A}}, p_\lambda) \le 1.64 \times 10^{-15}$, Monte Carlo agreement acceptance rates matching the honest device ($\approx 0.96$ at $\tau = 2.0$, $1.000$ for the greedy variant when $\mathcal{U} = \emptyset$, versus $0.000$ for uniform and echo baselines), and matching weighted collision statistics $Z_w / \sigma_Z$.
5. **Test 5 (Large-$n$ scaling, edge cases, & noise robustness):** Confirms $100\%$ exact discrete recovery and $A_{\mathcal{T}}$ error $\le 1.67 \times 10^{-15}$ up to $n = 100, L = 400$ (under $0.8\,\mathrm{s}$), including unsorted supports $b_t$, varied weight classes, forced untouched qubits ($|\mathcal{U}|$ up to $20$), and finite-precision unitary perturbations up to $\|\Delta G_t\|_2 = 10^{-4}$.
6. **Test 6 (Negative control):** On $50$ Haar-random $U(8)$ gates, the recovered top axis produces heavily entangled output operators ($\min \sigma_2/\sigma_1 = 0.6625$ vs $0.0000$ for concordant gates) and small random $M_1$ spectral gaps (mean $0.0234$, max $0.0987$ vs universal $\ge 0.5000$).
