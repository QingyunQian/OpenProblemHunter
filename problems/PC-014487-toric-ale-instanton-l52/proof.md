# Nonexistence of Smooth Toric Ricci-Flat ALE Gravitational Instantons with End $L(5,2)$

## 1. Main Theorem

**Theorem 1.1.** *No smooth, complete, connected, orientable toric Ricci-flat asymptotically locally Euclidean (ALE) four-manifold $(M,g)$ has end diffeomorphic to the lens space $L(5,2)$. Equivalently, every smooth toric Ricci-flat ALE gravitational instanton whose group at infinity $\Gamma \subset \mathrm{O}(4)$ has order $|\Gamma| = 5$ is a multi-Eguchi–Hanson metric with $5$ collinear centres (hyperkähler for one of its orientations, with end $L(5,1)$).*

Together with Theorem A and Corollary 5.5 of Andersson–Dahl–Nilsson [ADN26c] (which settle $|\Gamma| \in \{1, 2, 3, 4, 6\}$), this establishes the toric Bando–Kasue–Nakajima (BKN) conjecture for all groups at infinity of order $|\Gamma| \le 6$.

### Proof Architecture

The proof proceeds in five self-contained stages, with every combinatorial and interval-arithmetic check independently replayed in [`verify_all.py`](verify_all.py):

1. **Reduction to ternary diamond $L(5,2)$ chains (Section 2).** Any smooth toric ALE instanton with end $L(5,2)$ is hyperkähler for neither orientation; by [ADN26a, ADN26b, ADN26c, LS26], it is encoded by a positive soliton measure $\omega = \sum_{k=1}^n a_k \delta_{w_k}$ on $n$ turning points with degree $1 \le r \le n-2$ and a rod chain $\kappa = (\kappa_1, \dots, \kappa_{n-1}) \in \mathcal{D}$ satisfying $\kappa_j \in \{-1, 0, 1\}$, end vector $v_n \in \{(\pm 5, \pm 3), (\pm 5, \pm 2)\}$, and all interior rod vectors $v_1, \dots, v_{n-1}$ inside the open diamond $D(v_0, v_n)$ (an $8$-element integer lattice set). Smoothness requires all $n-1$ logarithmic cone errors $b_j(\xi)$ of the direction-matched homogeneous ALE model to vanish simultaneously ($b(\xi) = 0$).
2. **Convexity of the homogeneous ALE cone potential (Section 3).** For every $\kappa \in \mathcal{D}$ (all of which automatically satisfy $1 \le r \le n-2$), we give a self-contained proof that the ALE direction map $L_w \colon \mathbb{R}^n_{>0}/\mathbb{R}_{>0} \to C_r$ is a global real-analytic diffeomorphism, and that the homogeneous degree-$1$ cone potential $\Psi_\kappa(\xi) = \sum_{j=1}^{n-1} \xi_j b_j(\xi)$ is real-analytic and convex on $\mathbb{R}^{n-1}_{>0}$ with $\nabla \Psi_\kappa(\xi) = b(\xi)$. Consequently, a balanced metric ($b(\xi^*) = 0$) can exist only if $\mu(\kappa) := \inf_{\sum \xi_j = 1} \Psi_\kappa(\xi) = 0$. Any single positive trial configuration $\xi$ with $\min_j b_j(\xi) > 0$ certifies $\mu(\kappa) > 0$; any single positive trial configuration $\xi$ with $\Psi_\kappa(\xi) < 0$ certifies $\mu(\kappa) < 0$.
3. **Monotonicity under elementary chain deletions (Section 4).** We prove two exact, self-contained analytic monotonicity theorems via Hankel-determinant limits, Christoffel's identity, the discrete Wronskian identity, and the implicit function theorem:
   - **$\pm 1$-Deletion Monotonicity (Theorem 4.1):** Deleting any entry $\kappa_i = \sigma \in \{-1, +1\}$ (changing adjacent entries by $\kappa_{i\pm 1} \mapsto \kappa_{i\pm 1} - \sigma$) satisfies $\mu(C) \le \mu(C')$.
   - **Single-Zero Deletion Monotonicity (Theorem 4.2):** Deleting any interior entry $\kappa_i = 0$ ($2 \le i \le n-2$), which replaces $(\kappa_{i-1}, 0, \kappa_{i+1})$ by $\kappa_{i-1} + \kappa_{i+1}$ and lowers $(n, r) \mapsto (n-2, r-1)$, satisfies $\mu(C) \le \mu(C')$. This unifies both zero-pair deletion $(\dots, 0, 0, \dots) \to (\dots, \dots)$ (rule `R1`) and alternating single-zero deletion $(\dots, \pm 1, 0, \mp 1, \dots) \to (\dots, 0, \dots)$ (rule `R3`).
4. **Exact finite reduction to $n \le 9$ via a $300$-state DAG (Section 5).** We show that for every one of the $8$ admissible $L(5,2)$ end vectors, the $300$-state finite automaton encoding ternary diamond sequences that avoid safe reductions (`R1`, `R2`, `R3`) is $100\%$ acyclic with maximum directed path length $4$ edges. Exhaustive DFS across all $n \ge 1$ finds only $2$ canonical irreducible chains in $\mathcal{D}$ ($n=5$ and $n=7$). Hence every $\kappa \in \mathcal{D}_n$ for every $n \ge 8$ safely reduces into $\mathcal{D}_{n-1} \cup \mathcal{D}_{n-2}$. Moreover, all $47$ canonical chains in $\mathcal{D}_{10}$ safely reduce into the $26$ certified negative chains in $\mathcal{D}_8 \cup \mathcal{D}_9$.
5. **Rigorous $55$-digit Krawczyk interval-arithmetic certification of all $38$ canonical chains for $n \le 9$ (Section 6).** Exhaustive enumeration yields $0$ chains for $n \le 4$ and exactly $1 + 1 + 5 + 8 + 23 = 38$ canonical chains in $\mathcal{D}_5 \cup \dots \cup \mathcal{D}_9$. Using exact dyadic turning points $w_k = W_k / 2^{17}$ and outward-rounded $55$-digit interval arithmetic (`mpmath.iv`), Krawczyk contraction (norm $M_\infty < 10^{-22}$) certifies an exact positive direction-matched measure for all $38$ chains: $12$ chains have $\min_j b_j > 0$ (hence $\mu > 0$), and $26$ chains — including **all $23$ chains of $\mathcal{D}_9$** — have $\Psi(\xi) < 0$ (hence $\mu < 0$). Strong induction from $n = 9, 10$ proves $\mu(\kappa) < 0$ for every $\kappa \in \mathcal{D}_n$ for all $n \ge 9$, completing the proof that $\mu(\kappa) \ne 0$ for every $\kappa \in \mathcal{D}$.

---

## 2. Reduction to Ternary Diamond $L(5,2)$ Chains $\mathcal{D}$

Let $(M,g)$ be a smooth toric Ricci-flat ALE gravitational instanton in the sense of [ADN26c, Def. 2.1] whose end is diffeomorphic to $L(5,2)$. Fix orientations of $M$ and of the Lie algebra $\mathfrak{t}$ of $T^2$, and identify the period lattice $\Lambda \subset \mathfrak{t}$ with $\mathbb{Z}^2$ via the positively oriented $\mathbb{Z}$-basis $(v_1, v_0)$ as in [ADN26c, Section 2.2], so that $v_0 = (0,1)$, $v_1 = (1,0)$, and $\det(a,b) = a_1 b_2 - a_2 b_1$.

1. **Soliton representation and rod chain.** By [ADN26c, Lemma 2.3], $M$ is simply connected, all stabilizers are connected, and the $T^2$-action has $n \ge 1$ fixed points mapping to turning points $w_1 < \dots < w_n$ along the axis $\rho = 0$ of global Weyl coordinates. The primitive rod vectors $v_0, v_1, \dots, v_n \in \mathbb{Z}^2$ satisfy
   $$\det(v_{j-1}, v_j) = -1 \quad (1 \le j \le n), \qquad v_{j+1} = \kappa_j v_j - v_{j-1} \quad (1 \le j \le n-1),$$
   defining the chain $\kappa = (\kappa_1, \dots, \kappa_{n-1}) \in \mathbb{Z}^{n-1}$ of self-intersection numbers $S_j \cdot S_j = \kappa_j$, with last rod vector $v_n = (p, q)$. By [ADN26c, Theorem 4.3, Lemma 4.4] (citing [ADN26a, Thm. 10.1] and [ADN26b, Thm. 2.4]), there exist an integer $r \in \{0, \dots, n-1\}$ (the degree, equal to $b_2^-(M)$ and to the number of sign changes in $(p_1, \dots, p_n)$ by [ADN26c, Lemma 3.1]), a positive measure $\omega = \sum_{k=1}^n a_k \delta_{w_k}$ ($a_k > 0$), a positively oriented basis $(f_0, f_1)$ of $\mathfrak{t}$, and $\mathfrak{c} > 0$ such that
   $$v_j = \mathfrak{c}^{1/2} \bigl(H_r(\omega_{(j)}),\, H_{r+1}(\omega_{(j)})\bigr), \qquad 0 \le j \le n,$$
   where $\omega_{(j)} = -\sum_{k \le j} a_k \delta_{w_k} + \sum_{k > j} a_k \delta_{w_k}$ and $H_s(\tilde{\omega}) = \sum_{|S|=s} \prod_{k \in S} \tilde{\omega}_k \prod_{k<l \in S} (w_k - w_l)^2$ is the $s$-th Hankel determinant (Heine's formula).
2. **Non-hyperkählerity and end coordinates.** By [ADN26c, Lemma 2.6], $|p| = |\Gamma| = 5$ and the cross-section of the end is $L(5, q)$, so the $L(5,2)$ hypothesis is equivalent to $q \equiv \pm 2 \pmod{5}$. In particular $q \not\equiv \pm 1 \pmod{5}$, so $\Gamma$ is not conjugate in $\mathrm{O}(4)$ to a subgroup of $\mathrm{SU}(2)$. By [ADN26c, Proposition 5.3], the extreme degrees $r = 0$ and $r = n-1$ yield multi-Eguchi–Hanson metrics with end $L(n,1)$; hence $(M,g)$ is hyperkähler for neither orientation and $1 \le r \le n-2$ (so $n \ge 3$).
3. **Self-intersection bound.** Because $(M,g)$ is hyperkähler for neither orientation, Li–Sun's curvature identity [LS26, Lemma A.20] (also [ADN26b, Thm. 2.3]) forces
   $$\kappa_j \in \{-1, 0, 1\}, \qquad 1 \le j \le n-1.$$
4. **Diamond inequality and admissible ends.** Write $v_j = \alpha_j v_0 + \beta_j v_n$ with $\alpha_j = -\det(v_j, v_n)/p$ and $\beta_j = -\det(v_0, v_j)/p$, and put $\varepsilon = (-1)^r$ and $\tilde{v}_j := (\alpha_j + \varepsilon \beta_j,\, \alpha_j - \varepsilon \beta_j)$. By [ADN26c, Lemma 4.4], smoothness implies the normalized Hankel identities
   $$\tilde{V}_j(\omega) := \left(\frac{H_r(\omega_{(j)})}{H_r(\omega)},\, \frac{H_{r+1}(\omega_{(j)})}{H_{r+1}(\omega)}\right) = \tilde{v}_j, \qquad 0 \le j \le n. \tag{2.1}$$
   Since $1 \le r \le n-2$, the diamond inequality [ADN26c, Proposition 4.6] confines every interior rod vector to the open diamond $D(v_0, v_n)$:
   $$|\det(v_0, v_j)| + |\det(v_j, v_n)| < |p| = 5, \qquad 1 \le j \le n-1. \tag{2.2}$$

**Lemma 2.1 (Classification of $\mathcal{D}$).** *Define $\mathcal{D} = \bigcup_{n \ge 3} \mathcal{D}_n$ to be the set of all chains $\kappa \in \{-1, 0, 1\}^{n-1}$ whose rod vectors $v_0 = (0,1)$, $v_1 = (1,0)$, $v_{j+1} = \kappa_j v_j - v_{j-1}$ satisfy $|p| = 5$, $q \equiv \pm 2 \pmod{5}$, and $v_j \in D(v_0, v_n)$ for all $1 \le j \le n-1$. Then:*
1. *The end vector $v_n = (p, q)$ belongs to the $8$-element set $\{(\pm 5, \pm 3), (\pm 5, \pm 2)\}$, and for each such $v_n$ the set $D(v_0, v_n) \cap (\mathbb{Z}^2 \setminus \{0\})$ contains exactly $8$ lattice points.*
2. *Every $\kappa \in \mathcal{D}$ satisfies $\kappa_1 \ne 0$ and $\kappa_{n-1} \ne 0$.*
3. *Every $\kappa \in \mathcal{D}_n$ automatically satisfies $1 \le r \le n-2$.*
4. *$\mathcal{D}_n$ is invariant under the $4$-element orientation/reversal group $D_2 = \{\kappa,\, \mathrm{rev}(\kappa),\, -\kappa,\, -\mathrm{rev}(\kappa)\}$.*

*Proof.*
(1) Applying (2.2) at $j = 1$ with $v_1 = (1,0)$ yields $|\det((0,1),(1,0))| + |\det((1,0),(p,q))| = 1 + |q| < 5$, so $|q| \le 3$. Together with $|p| = 5$ and $q \equiv \pm 2 \pmod{5}$, this restricts $v_n$ to $\{(\pm 5, \pm 3), (\pm 5, \pm 2)\}$. For $v_n = (5,-3)$, $|x| + |3x + 5y| < 5$ has the $8$ nonzero integer solutions $\pm(1,0), \pm(1,-1), \pm(2,-1), \pm(3,-2)$, and the other $7$ cases follow from $v \mapsto -v$, $(x,y) \mapsto (x,-y)$, and the shear $(x,y) \mapsto (x, y+x)$ sending $(5,-3)$ to $(5,2)$ while fixing $v_0 = (0,1)$ and mapping $(1,0)$ to $(1,1)$.

(2) If $\kappa_1 = 0$, then $v_2 = -v_0 = (0,-1)$, for which $|\det(v_0, v_2)| + |\det(v_2, v_n)| = 0 + |p| = 5 \not< 5$, contradicting $v_2 \in D(v_0, v_n)$. Similarly, $\kappa_{n-1} = 0$ gives $v_{n-2} = -v_n \notin D(v_0, v_n)$.

(3) By (2), $\kappa_1 \in \{-1, +1\}$, so $v_2 = (\kappa_1, -1)$. If $\kappa_1 = -1$, then $p_1 = 1 > 0 > -1 = p_2$ already produces a sign change, so $r \ge 1$. If $\kappa_1 = +1$, then $v_2 = (1,-1) \in D(v_0, v_n)$ gives $1 + |q + p| < 5$, which together with $1 + |q| < 5$, $|p|=5$, $q \equiv \pm 2 \pmod 5$ forces $q/p \in \{-3/5, -2/5\}$. Since $v_2 = (1,-1)$ has slope $-1 < q/p$, the clockwise turning from $v_0$ to $v_2$ has already passed the line $\mathbb{R} v_n$; hence the total clockwise turning $\Theta$ from $v_0$ to $v_n$ exceeds $\pi$, so $r = \lfloor \Theta/\pi \rfloor \ge 1$. Applying the same argument to $-\mathrm{rev}(\kappa) \in \mathcal{D}_n$ gives $\bar{r} = n - 1 - r \ge 1$, so $1 \le r \le n-2$.

(4) Reversing $\mathfrak{t}$ replaces $\kappa$ by $\mathrm{rev}(\kappa)$ (preserving $D(v_0, v_n)$ up to $\mathrm{GL}_2(\mathbb{Z})$); replacing $\kappa$ by $-\kappa$ maps $v_j = (p_j, q_j)$ to $((-1)^{j-1} p_j, (-1)^j q_j)$, which preserves $\det(v_{j-1}, v_j) = -1$ and the diamond inequality identically. $\square$

---

## 3. The Homogeneous ALE Cone Potential and Convexity

Fix any chain $\kappa \in \mathcal{D}_n$ (more generally, any rod chain with $p \ne 0$ and $1 \le r \le n-2$). Write $\tilde{v}_j = (\alpha_j + \varepsilon \beta_j,\, \alpha_j - \varepsilon \beta_j)$ for $0 \le j \le n$, so $\tilde{v}_0 = (1,1)$, $\tilde{v}_n = \varepsilon(1,-1)$, and $\det(\tilde{v}_{j-1}, \tilde{v}_j) = -2\varepsilon/p = -2/|p| < 0$ (since $p$ has sign $\varepsilon = (-1)^r$ by [ADN26c, Lemma 3.1]). Thus the clockwise steps $s_j \in (0,\pi)$ from $\tilde{v}_{j-1}$ to $\tilde{v}_j$ lie in the open cell
$$C_r = \left\{(s_1, \dots, s_n) \in (0,\pi)^n : \sum_{j=1}^n s_j = \left(r + \tfrac{1}{2}\right)\pi\right\}.$$

### 3.1 Orthogonal Projection Representation and Coupled Transport

Given separated nodes $w_1 < \dots < w_n$ and positive weights $a = (a_1, \dots, a_n) \in \mathbb{R}^n_{>0}$ (forming $\omega = \sum_{k=1}^n a_k \delta_{w_k}$), put $Z = \mathrm{diag}(w_1, \dots, w_n)$ and let $\mathcal{W}_s = \mathrm{span}\{(\sqrt{a_k} w_k^l)_{k=1}^n : 0 \le l < s\} \subset \mathbb{R}^n$ for $1 \le s \le n-1$. Let $P_s$ be the orthogonal projection onto $\mathcal{W}_s$, and set
$$T_- := I - 2 P_r, \qquad T_+ := I - 2 P_{r+1}, \qquad P_{r+1} - P_r = q q^T \quad (\|q\| = 1),$$
so $T_\pm$ are symmetric orthogonal involutions ($T_\pm^2 = I$) and $T_+ = T_- - 2 q q^T$. Let $E_j = \mathrm{diag}(1,\dots,1,0,\dots,0)$ be the projection onto the first $j$ coordinates, and let $(A)_{[j]}$ denote the leading $j \times j$ principal submatrix of $A$.

**Lemma 3.1 (Projection dictionary; cf. [ADN26b, Prop. C.3], [Aks26, App. C.3]).** *For every $0 \le j \le n$,*
$$\frac{H_r(\omega_{(j)})}{H_r(\omega)} = \det\bigl((T_-)_{[j]}\bigr), \qquad \frac{H_{r+1}(\omega_{(j)})}{H_{r+1}(\omega)} = \det\bigl((T_+)_{[j]}\bigr). \tag{3.1}$$
*Moreover, $P_r Z (I - P_{r+1}) = 0$.*

*Proof.* Let $W_s$ be the $n \times s$ matrix with columns $(\sqrt{a_k} w_k^l)_{k=1}^n$, $0 \le l < s$, so $M_s(\omega) = W_s^T W_s$, $P_s = W_s M_s(\omega)^{-1} W_s^T$, and $M_s(\omega_{(j)}) = W_s^T (I - 2 E_j) W_s$. By Sylvester's determinant identity,
$$\frac{H_s(\omega_{(j)})}{H_s(\omega)} = \det\bigl(I - 2 M_s(\omega)^{-1} W_s^T E_j W_s\bigr) = \det(I - 2 E_j P_s).$$
The first $j$ rows of $I - 2 E_j P_s$ are those of $I - 2 P_s$ and the last $n - j$ rows are those of $I$, so $\det(I - 2 E_j P_s) = \det((I - 2 P_s)_{[j]})$. Finally, multiplying a polynomial of degree $< r$ by $z$ gives a polynomial of degree $< r + 1$, so $Z \mathcal{W}_r \subset \mathcal{W}_{r+1}$, i.e. $(I - P_{r+1}) Z P_r = 0$, and transposing gives $P_r Z (I - P_{r+1}) = 0$. $\square$

For a smooth one-parameter variation $s \mapsto (w(s), a(s))$ with derivative $\delta = \left.\frac{d}{ds}\right|_{s=0}$, write $\tilde{V}_j = (\det((T_-)_{[j]}), \det((T_+)_{[j]}))$.

**Lemma 3.2 (Coupled triangular transport through singular blocks; cf. [ADN26b, Lemma C.5], [Aks26, Lemma C.1]).** *Along any smooth variation preserving all interior ray directions $[\tilde{V}_j]$ ($1 \le j \le n-1$) to first order, there exists a unique lower triangular $n \times n$ matrix $K$ such that*
$$\delta T_- = K T_- + T_- K^T, \qquad \delta q = K q, \qquad \delta T_+ = K T_+ + T_+ K^T. \tag{3.2}$$
*Furthermore, $S := K + K^T$ satisfies*
$$S T_\pm + T_\pm S = 0, \qquad S q = 0, \qquad \operatorname{tr}(K) = \tfrac{1}{2}\operatorname{tr}(S) = 0, \tag{3.3}$$
*and the logarithmic ray-length variations $\delta \tilde{V}_j = (\delta b_j) \tilde{V}_j$ satisfy $\delta b_j = 2 \operatorname{tr}(K_{[j]})$ for $0 \le j \le n$.*

*Proof.* Set $T^\lambda := T_- - 2\lambda q q^T$ for $\lambda \in \mathbb{R}$, so $T^0 = T_-$ and $T^1 = T_+$. By the matrix determinant lemma, $m_j(\lambda) := \det(T^\lambda_{[j]}) = (1 - \lambda) m_j(0) + \lambda m_j(1)$, with $\hat{m}_j = (m_j(0), m_j(1)) = \tilde{V}_j$. By [ADN26a, Prop. 5.2], $\det(\tilde{V}_{j-1}, \tilde{V}_j) < 0$ for $1 \le j \le n$, so no $\hat{m}_j$ vanishes and we may fix $\lambda \in \mathbb{R}$ with $m_j(\lambda) \ne 0$ for all $1 \le j \le n$. Since all leading minors of the symmetric matrix $T^\lambda$ are nonzero, $T^\lambda$ admits a unique $L D L^T$ factorization ($L$ unit lower triangular, $D$ invertible diagonal), and differentiating it yields a unique lower triangular $K$ with $\delta T^\lambda = K T^\lambda + T^\lambda K^T$.

Put $e := \delta q - K q$ and $\varphi_j := q_{[j]}^T (T^\lambda_{[j]})^{-1} q_{[j]}$ ($\varphi_0 = 0$). By the matrix determinant lemma, $m_j(\lambda') = m_j(\lambda)(1 - 2(\lambda' - \lambda)\varphi_j)$ for any $\lambda' \ne \lambda$. Since $[\hat{m}_j]$ is preserved to first order for $1 \le j \le n$ (trivial at $j = n$ since $\tilde{V}_n = \varepsilon(1,-1)$ is constant), $\delta \varphi_j = 0$ for all $1 \le j \le n$. Because $K$ is lower triangular, $\delta T^\lambda_{[j]} = K_{[j]} T^\lambda_{[j]} + T^\lambda_{[j]} K_{[j]}^T$ and $(K q)_{[j]} = K_{[j]} q_{[j]}$, giving
$$0 = \delta \varphi_j = 2 e_{[j]}^T (T^\lambda_{[j]})^{-1} q_{[j]}, \qquad 1 \le j \le n.$$
This is a lower triangular linear system for $e = (e_1, \dots, e_n)^T$ whose $j$-th diagonal coefficient is $g_j = ((T^\lambda_{[j]})^{-1} q_{[j]})_j$. By Schur complementation on $T^\lambda_{[j]}$, the increment $\varphi_j - \varphi_{j-1}$ equals $(m_j(\lambda)/m_{j-1}(\lambda)) g_j^2$, while directly from $m_j(\lambda')/m_j(\lambda) = 1 - 2(\lambda'-\lambda)\varphi_j$ we obtain
$$\varphi_j - \varphi_{j-1} = \frac{-\det(\hat{m}_{j-1}, \hat{m}_j)}{2 m_{j-1}(\lambda) m_j(\lambda)} \implies g_j^2 = \frac{-\det(\tilde{V}_{j-1}, \tilde{V}_j)}{2 m_j(\lambda)^2} > 0.$$
Hence $g_j \ne 0$ for all $j$, forcing $e = 0$, i.e. $\delta q = K q$, and subtracting $-2\lambda(\delta q\, q^T + q\, \delta q^T)$ from $\delta T^\lambda$ yields $\delta T_- = K T_- + T_- K^T$ and $\delta T_+ = K T_+ + T_+ K^T$. For every $\lambda'' \in \mathbb{R}$, $\delta m_j(\lambda'') = \operatorname{tr}(\operatorname{adj}(T^{\lambda''}_{[j]}) (K_{[j]} T^{\lambda''}_{[j]} + T^{\lambda''}_{[j]} K_{[j]}^T)) = 2 \operatorname{tr}(K_{[j]}) m_j(\lambda'')$, giving $\delta \tilde{V}_j = 2 \operatorname{tr}(K_{[j]}) \tilde{V}_j$, i.e. $\delta b_j = 2 \operatorname{tr}(K_{[j]})$.

Differentiating $T_\pm^2 = I$ gives $0 = \delta T_\pm T_\pm + T_\pm \delta T_\pm = K + T_\pm K^T T_\pm + T_\pm K T_\pm + K^T = S + T_\pm S T_\pm$, so $S T_\pm + T_\pm S = 0$. Subtracting gives $S(q q^T) + (q q^T) S = 0$; right-multiplying by $q$ yields $S q + (q^T S q) q = 0$, and taking the inner product with $q$ gives $2 q^T S q = 0$, hence $S q = 0$. Finally, $\operatorname{tr}(S) = -\operatorname{tr}(T_- S T_-) = -\operatorname{tr}(S) = 0$. $\square$

### 3.2 First Law, Positive-Semidefinite Hessian, and Global Convexity

**Theorem 3.3 (Homogeneous first law and Hessian identity).** *Along any smooth direction-preserving variation $(w(s), a(s))$ with rod lengths $\xi_j = w_{j+1} - w_j$ ($1 \le j \le n-1$) and transport matrix $K$ from Lemma 3.2:*
$$\sum_{j=1}^{n-1} \xi_j \, \delta b_j = -\operatorname{tr}(Z S) = 0, \tag{3.4}$$
$$\sum_{j=1}^{n-1} \delta \xi_j \, \delta b_j = -\operatorname{tr}(\delta Z \, S) = \sum_{1 \le j < i \le n} (w_i - w_j) K_{ij}^2 \ge 0. \tag{3.5}$$

*Proof.* Since $\operatorname{tr}(K) = 0$, summation by parts yields, for any real numbers $c_1, \dots, c_n$,
$$\sum_{j=1}^{n-1} (c_{j+1} - c_j) \cdot 2\operatorname{tr}(K_{[j]}) = 2 \sum_{i=1}^n K_{ii}(c_n - c_i) = -2 \sum_{i=1}^n c_i K_{ii} = -\operatorname{tr}\bigl(\mathrm{diag}(c_1,\dots,c_n) S\bigr). \tag{3.6}$$
By (3.3), $S P_r = \frac{1}{2}(S - S T_-) = \frac{1}{2}(S + T_- S) = (I - P_r) S$, and similarly $P_{r+1} S = S (I - P_{r+1})$ and $S q = 0$. Hence $P_r S P_r = 0$, $(I - P_{r+1}) S (I - P_{r+1}) = 0$, and $S$ decomposes strictly off-diagonally as
$$S = A + A^T, \qquad A := P_r S (I - P_{r+1}) = P_r S = S (I - P_{r+1}). \tag{3.7}$$
Using $P_r Z (I - P_{r+1}) = 0$ (Lemma 3.1) and its transpose $(I - P_{r+1}) Z P_r = 0$, we obtain
$$\operatorname{tr}(Z S) = \operatorname{tr}\bigl(Z P_r S (I - P_{r+1})\bigr) + \operatorname{tr}\bigl(Z (I - P_{r+1}) S P_r\bigr) = \operatorname{tr}\bigl((I - P_{r+1}) Z P_r S\bigr) + \operatorname{tr}\bigl(P_r Z (I - P_{r+1}) S\bigr) = 0,$$
which with (3.6) at $c_i = w_i$ proves (3.4).

Next, differentiate $P_r Z (I - P_{r+1}) = 0$, multiply on the left by $P_r$ and on the right by $(I - P_{r+1})$:
$$0 = P_r (\delta P_r) Z (I - P_{r+1}) + P_r (\delta Z)(I - P_{r+1}) - P_r Z (\delta P_{r+1})(I - P_{r+1}). \tag{3.8}$$
Since $P_r = \frac{1}{2}(I - T_-)$ and $\delta T_- = K T_- + T_- K^T = S - 2(K P_r + P_r K^T)$, we have $\delta P_r = K P_r + P_r K^T - \frac{1}{2} S$. Because $P_r S P_r = 0$, we have $P_r K P_r = -P_r K^T P_r$ and hence
$$P_r (\delta P_r) = P_r K^T (I - P_r) - \tfrac{1}{2} P_r S = \bigl(\tfrac{1}{2} P_r S - P_r K\bigr)(I - P_r).$$
Since $P_r Z (I - P_{r+1}) = 0$ and $P_r S = A = A (I - P_{r+1})$, the first term of (3.8) simplifies to
$$P_r (\delta P_r) Z (I - P_{r+1}) = \tfrac{1}{2} A Z (I - P_{r+1}) - P_r K Z (I - P_{r+1}).$$
Similarly, $P_{r+1} (\delta P_{r+1})(I - P_{r+1}) = P_{r+1}(K^T - \frac{1}{2} S)(I - P_{r+1})$, and since $P_r Z = P_r Z P_{r+1}$ and $P_{r+1} S (I - P_{r+1}) = A = P_r A$, the third term of (3.8) simplifies to
$$-P_r Z (\delta P_{r+1})(I - P_{r+1}) = -P_r Z K^T (I - P_{r+1}) + \tfrac{1}{2} P_r Z A.$$
Substituting both into (3.8) gives
$$0 = P_r (\delta Z - K Z - Z K^T)(I - P_{r+1}) + \tfrac{1}{2} A Z (I - P_{r+1}) + \tfrac{1}{2} P_r Z A. \tag{3.9}$$
Multiply (3.9) on the left by $A^T = (I - P_{r+1}) S P_r$ and take the trace, and add the trace of the transpose of (3.9) multiplied on the left by $A$. Because $A^T P_r = A^T$, $(I - P_{r+1}) A^T = A^T$, $A + A^T = S$, and $\operatorname{tr}(S Z K^T) = \operatorname{tr}(K Z S) = \operatorname{tr}(S K Z)$, we obtain
$$0 = \operatorname{tr}(S \, \delta Z) - 2 \operatorname{tr}(S K Z) + \operatorname{tr}\bigl((A^T A + A A^T) Z\bigr).$$
Since $A^2 = 0$ (as $(I - P_{r+1}) P_r = 0$), $S^2 = (A + A^T)^2 = A^T A + A A^T$. Therefore
$$0 = \operatorname{tr}(S \, \delta Z) + \operatorname{tr}\bigl(S(S - 2K) Z\bigr) = \operatorname{tr}(S \, \delta Z) + \operatorname{tr}\bigl((K + K^T)(K^T - K) Z\bigr).$$
Expanding $(K + K^T)(K^T - K) = (K^T)^2 - K^2 + K K^T - K^T K$ and noting $\operatorname{tr}((K^T)^2 Z) = \operatorname{tr}(Z K^2) = \operatorname{tr}(K^2 Z)$ (as $Z^T = Z$), the first two terms cancel identically, leaving
$$-\operatorname{tr}(\delta Z \, S) = \operatorname{tr}\bigl((K K^T - K^T K) Z\bigr) = \sum_{i,j=1}^n (w_i - w_j) K_{ij}^2 = \sum_{1 \le j < i \le n} (w_i - w_j) K_{ij}^2 \ge 0,$$
where the last equality uses that $K$ is lower triangular ($K_{ij} = 0$ for $i < j$). Combining with (3.6) at $c_i = \delta w_i$ yields (3.5). $\square$

**Proposition 3.4 (Global diffeomorphism and convexity of $\Psi_\kappa$).** *Let $n \ge 3$ and $1 \le r \le n-2$.*
1. *(Local and global invertibility)* *For any fixed separated nodes $w_1 < \dots < w_n$, the ALE direction map $L_w \colon \mathbb{R}^n_{>0}/\mathbb{R}_{>0} \to C_r$ sending $[a]$ to the clockwise steps $(s_1, \dots, s_n)$ of $\tilde{V}_j(\omega)$ is a global real-analytic diffeomorphism.*
2. *(Convexity of the cone potential)* *For any chain $\kappa$ with $p \ne 0$ and $1 \le r \le n-2$, let $\omega(\xi)$ be the unique (up to scaling) positive measure on $w(\xi) = (0, \xi_1, \xi_1 + \xi_2, \dots, \sum_{j=1}^{n-1} \xi_j)$ direction-matched to $\tilde{v}_0, \dots, \tilde{v}_n$, with multipliers $\tilde{V}_j(\omega(\xi)) = e^{b_j(\xi)} \tilde{v}_j$ ($1 \le j \le n-1$). Then $b \colon \mathbb{R}^{n-1}_{>0} \to \mathbb{R}^{n-1}$ is real-analytic, homogeneous of degree $0$, and is the gradient of the real-analytic, positively homogeneous degree-$1$, convex function*
   $$\Psi_\kappa(\xi) := \sum_{j=1}^{n-1} \xi_j b_j(\xi) \qquad (\xi \in \mathbb{R}^{n-1}_{>0}), \qquad \nabla \Psi_\kappa(\xi) = b(\xi). \tag{3.10}$$
3. *(Sign obstruction)* *Set $\mu(\kappa) := \inf_{\xi \in \mathbb{R}^{n-1}_{>0},\, \sum \xi_j = 1} \Psi_\kappa(\xi)$. For every $\xi \in \mathbb{R}^{n-1}_{>0}$ with $\sum_{j=1}^{n-1} \xi_j = 1$,*
   $$\min_{1 \le j \le n-1} b_j(\xi) \le \mu(\kappa) \le \Psi_\kappa(\xi) = \sum_{j=1}^{n-1} \xi_j b_j(\xi). \tag{3.11}$$
   *If there exists a balanced configuration $\xi^* \in \mathbb{R}^{n-1}_{>0}$ with $b(\xi^*) = 0$, then necessarily $\mu(\kappa) = 0$. In particular, if $\mu(\kappa) > 0$ or $\mu(\kappa) < 0$, then no balanced positive measure exists for $\kappa$.*

*Proof.*
(1) Fix $w_1 < \dots < w_n$ and normalize $a_1 = 1$. Suppose $\dot{a} = (\dot{a}_1, \dots, \dot{a}_n)$ with $\dot{a}_1 = 0$ lies in $\ker d L_w(a)$, and consider the direction-preserving variation $(w, a + s\dot{a})$ with $\delta Z = 0$. By (3.5), $\sum_{i>j}(w_i - w_j) K_{ij}^2 = 0$; since $w_i > w_j$ for $i > j$, $K$ is diagonal, so $S = 2K$. Then $K T_- + T_- K = 0$ implies $\delta T_- = K T_- + T_- K^T = 0$, and similarly $\delta T_+ = 0$, so $\delta P_r = \delta P_{r+1} = 0$. Moreover $K^2$ is a diagonal matrix commuting with $P_r$. We verify irreducibility of $P_r$: if a non-scalar diagonal matrix commutes with $P_r$, then $\mathcal{W}_r$ splits as $(\mathcal{W}_r \cap \mathbb{R}^{J'}) \oplus (\mathcal{W}_r \cap \mathbb{R}^{J''})$ for a nontrivial partition $\{1,\dots,n\} = J' \sqcup J''$; since a nonzero polynomial of degree $< r$ has at most $r - 1$ zeros, $\dim(\mathcal{W}_r \cap \mathbb{R}^{J'}) \le \max(0, r - |J''|)$ and $\dim(\mathcal{W}_r \cap \mathbb{R}^{J''}) \le \max(0, r - |J'|)$, whose sum is at most $\max(0, r - |J'|, r - |J''|, 2r - n) < r$ (as $1 \le r \le n-1$ and $|J'|, |J''| \ge 1$), a contradiction. Thus $K^2 = c I$; since $K q = \frac{1}{2} S q = 0$ and $\|q\| = 1$, $c = 0$ and $K = 0$.

Now write $\upsilon_k = \delta a_k / (2 a_k)$ and $\mathsf{w}_l = (\sqrt{a_k} w_k^l)_{k=1}^n$. Since $\delta P_r = 0$, differentiating $P_r \mathsf{w}_l = \mathsf{w}_l$ gives $(I - P_r)(\mathrm{diag}(\upsilon_k) \mathsf{w}_l) = 0$ for all $0 \le l \le r - 1$, i.e. $\mathrm{diag}(\upsilon_k) \mathcal{W}_r \subset \mathcal{W}_r$. Taking $l = 0$ (valid since $r \ge 1$) yields a polynomial $p \in \mathbb{R}[x]$ of degree $\le r - 1$ such that $\upsilon_k = p(w_k)$ for all $1 \le k \le n$. If $d := \deg p \ge 1$, put $m := r - d \in \{0, \dots, r - 1\}$. Then $\mathrm{diag}(\upsilon_k) \mathsf{w}_m \in \mathcal{W}_r$, so there exists a polynomial $q \in \mathbb{R}[x]$ of degree $\le r - 1$ such that $w_k^m p(w_k) = q(w_k)$ for all $1 \le k \le n$. The nonzero polynomial $x^m p(x) - q(x)$ has exact degree $r \le n - 2 < n$ yet vanishes at all $n$ distinct points $w_1, \dots, w_n$, a contradiction. Therefore $\deg p = 0$, so $\upsilon_k$ is constant; since $\dot{a}_1 = 0$, $\dot{a} = 0$.

Thus $L_w$ is a local diffeomorphism at every $[a] \in \mathbb{R}^n_{>0}/\mathbb{R}_{>0}$. By [ADN26a, Propositions 9.2 and 9.3], $L_w$ is proper of degree $\pm 1$ onto the convex (hence simply connected) cell $C_r$. A proper local diffeomorphism onto a connected, simply connected manifold is a global diffeomorphism.

(2) By (1) and the real-analytic implicit function theorem, $\xi \mapsto (a(\xi), b(\xi))$ is real-analytic on $\mathbb{R}^{n-1}_{>0}$. Since scaling $w \mapsto \lambda w$ multiplies $H_s(\omega_{(j)})$ by $\lambda^{s(s-1)}$ uniformly in $j$, $b(\lambda \xi) = b(\xi)$ is homogeneous of degree $0$. Differentiating $\Psi_\kappa(\xi) = \sum_{j=1}^{n-1} \xi_j b_j(\xi)$ and applying the homogeneous first law (3.4) gives
$$d\Psi_\kappa = \sum_{j=1}^{n-1} b_j(\xi) \, d\xi_j + \sum_{j=1}^{n-1} \xi_j \, db_j = \sum_{j=1}^{n-1} b_j(\xi) \, d\xi_j,$$
so $\nabla \Psi_\kappa = b$. Consequently, the Hessian $D^2 \Psi_\kappa = D_\xi b$ is symmetric, and by (3.5) it is positive semidefinite everywhere on the convex domain $\mathbb{R}^{n-1}_{>0}$; hence $\Psi_\kappa$ is convex.

(3) For any $\xi, \eta \in \mathbb{R}^{n-1}_{>0}$ with $\sum \xi_j = \sum \eta_j = 1$, convexity of $\Psi_\kappa$ gives
$$\Psi_\kappa(\eta) \ge \Psi_\kappa(\xi) + \nabla \Psi_\kappa(\xi) \cdot (\eta - \xi) = \xi \cdot b(\xi) + b(\xi) \cdot (\eta - \xi) = \sum_{j=1}^{n-1} \eta_j b_j(\xi) \ge \min_{1 \le j \le n-1} b_j(\xi).$$
Taking the infimum over $\eta$ yields $\min_j b_j(\xi) \le \mu(\kappa) \le \Psi_\kappa(\xi)$. Finally, if $b(\xi^*) = 0$ for some $\xi^* \in \mathbb{R}^{n-1}_{>0}$, then $\Psi_\kappa(\eta) \ge \Psi_\kappa(\xi^*) + b(\xi^*) \cdot (\eta - \xi^*) = 0$ for all $\eta \in \mathbb{R}^{n-1}_{>0}$ while $\Psi_\kappa(\xi^*/\sum \xi^*_j) = 0$, forcing $\mu(\kappa) = 0$. $\square$

### 3.3 Symmetry Invariance of $\mu(\kappa)$ under $D_2$

**Lemma 3.5 (Particle-hole duality and axis reversal).** *For every $\kappa \in \mathcal{D}$,*
$$\mu(\kappa) = \mu(-\kappa) = \mu(\mathrm{rev}(\kappa)) = \mu(-\mathrm{rev}(\kappa)). \tag{3.12}$$

*Proof.* Given $\omega = \sum_{k=1}^n a_k \delta_{w_k}$ on $w_1 < \dots < w_n$, put $D(x) = \prod_{k=1}^n (x - w_k)$ and define the dual positive measure $\omega^\vee = \sum_{k=1}^n a_k^\vee \delta_{w_k}$ with $a_k^\vee = (a_k D'(w_k)^2)^{-1} > 0$, and $c_\omega = \bigl(\prod_{k=1}^n a_k\bigr) \prod_{1 \le k < l \le n} (w_k - w_l)^2 > 0$. For every $S \subset \{1, \dots, n\}$, using $\prod_{k \in S} D'(w_k)^2 = \Delta_S^4 \prod_{k \in S, l \in S^c} (w_k - w_l)^2$ and $(-1)^{|S \cap \{1,\dots,j\}|} = (-1)^j (-1)^{|S^c \cap \{1,\dots,j\}|}$ gives $c_\omega P_S(\omega^\vee_{(j)}) = (-1)^j P_{S^c}(\omega_{(j)})$, and summing over $|S| = s$ yields
$$c_\omega H_s(\omega^\vee_{(j)}) = (-1)^j H_{n-s}(\omega_{(j)}), \qquad 0 \le s, j \le n. \tag{3.13}$$
Dividing by $j = 0$ shows that the normalized Hankel vectors of $(\omega^\vee, n-1-r)$ equal $(-1)^j (\tilde{V}_j^{(2)}(\omega), \tilde{V}_j^{(1)}(\omega))$. Under $v_j \mapsto (-1)^j v_j$ and swapping the two components of $\tilde{V}_j$, the recurrence $v_{j+1} + v_{j-1} = \kappa_j v_j$ transforms into $-\kappa$, degree $r$ becomes $n - 1 - r$, and every multiplier $a_j(\xi) = e^{b_j(\xi)}$ is preserved identically; hence $\Psi_{-\kappa}(\xi) = \Psi_\kappa(\xi)$ and $\mu(-\kappa) = \mu(\kappa)$.

For axis reversal $\mathrm{rev}(\kappa) = (\kappa_{n-1}, \dots, \kappa_1)$, reflecting $w_k \mapsto -w_{n+1-k}$ and $a_k \mapsto a_{n+1-k}$ sends $\xi \mapsto \mathrm{rev}(\xi)$, maps $\omega_{(j)}$ to $-\omega^{\mathrm{rev}}_{(n-j)}$, preserves $r$, and sends $b_j(\xi) \mapsto b_{n-j}(\mathrm{rev}(\xi))$, so $\Psi_{\mathrm{rev}(\kappa)}(\mathrm{rev}(\xi)) = \Psi_\kappa(\xi)$ and $\mu(\mathrm{rev}(\kappa)) = \mu(\kappa)$. $\square$

---

## 4. Monotonicity under Elementary Chain Deletions

We now prove the two exact analytic monotonicity theorems that reduce all chains in $\mathcal{D}$ of arbitrary length $n$ to a finite set.

### 4.1 $\pm 1$-Deletion Monotonicity (Rule `R2`)

**Theorem 4.1 ($\pm 1$-Deletion Monotonicity; cf. [Aks26, App. C.5]).** *Let $C = (\kappa_1, \dots, \kappa_{n-1}) \in \mathcal{D}_n$ ($n \ge 4$) contain an entry $\kappa_i = \sigma \in \{+1, -1\}$ ($1 \le i \le n-1$), and let $C'$ be the length-$(n-1)$ chain obtained by deleting $\kappa_i$ and replacing each existing neighbor $\kappa_{i\pm 1}$ by $\kappa_{i\pm 1} - \sigma$. Assume $C'$ has degree $1 \le r' \le n - 3$ (which holds automatically whenever $C' \in \mathcal{D}_{n-1}$). Then*
$$\mu(C) \le \mu(C'). \tag{4.1}$$

*Proof.* By Lemma 3.5 (particle-hole duality $\kappa \mapsto -\kappa$), we may assume $\sigma = +1$, so $v_i = v_{i-1} + v_{i+1}$. Deleting $v_i$ leaves the smooth rod sequence $(v_0, \dots, v_{i-1}, v_{i+1}, \dots, v_n)$ of $C'$ (after an $\mathrm{SL}_2(\mathbb{Z})$ change of basis fixing $v_0$ if $i = 1$) with the same degree $r' = r$, since $v_i$ lies in the open positive cone spanned by $v_{i-1}$ and $v_{i+1}$.

Fix any $\xi' \in \mathbb{R}^{n-2}_{>0}$ with $\sum \xi'_j = 1$, giving nodes $w'_1 < \dots < w'_{n-1}$, and let $\omega' = \sum_{k=1}^{n-1} a'_k \delta_{w'_k}$ ($a'_1 = 1$) be the unique positive direction-matched measure for $C'$ (Proposition 3.4(1)), with $\tilde{V}'_j = m'_j \tilde{v}'_j$ ($m'_0 = m'_{n-1} = 1$, $m'_j > 0$). For $\varepsilon > 0$ small, split the $i$-th atom $a'_i \delta_{w'_i}$ into two atoms at $w'_i$ and $w'_i + \varepsilon$ (or $w'_{n-1} - \varepsilon, w'_{n-1}$ if $i = n-1$) with weights $s a'_i$ and $(1-s) a'_i$, where $s \in (0,1)$, keeping all other nodes and weights fixed. Let $\omega_\varepsilon$ denote the resulting $n$-atom measure, and let $u = (\hat{a}, s) \in \mathbb{R}^{n-2}_{>0} \times (0,1)$ record the $n-2$ relative weights of $\omega'$ and the split fraction $s$.

As $\varepsilon \to 0^+$, every $q$-subset $S$ in Heine's formula containing both split atoms carries the factor $\varepsilon^2 \to 0$, so:
- For $j \le i - 1$ (both split atoms carry sign $+1$): $H_q(\omega_{\varepsilon,(j)}) \to H_q(\omega'_{(j)})$;
- For $j \ge i + 1$ (both split atoms carry sign $-1$): $H_q(\omega_{\varepsilon,(j)}) \to H_q(\omega'_{(j-1)})$;
- For $j = i$ (the left atom carries $-1$ and the right $+1$, total weight $(1-2s)a'_i = (1-s)(+a'_i) + s(-a'_i)$): by affinity of $H_q$ in a single atom weight,
  $$H_q(\omega_{\varepsilon,(i)}) \to (1 - s) H_q(\omega'_{(i-1)}) + s H_q(\omega'_{(i)}).$$
Hence at $\varepsilon = 0$, the normalized vector on the new rod $I_i = (w'_i, w'_i + \varepsilon)$ is
$$\tilde{V}_{\text{new}, i} = (1 - s) \tilde{V}'_{i-1} + s \tilde{V}'_i = (1 - s) m'_{i-1} \tilde{v}_{i-1} + s m'_i \tilde{v}_{i+1}.$$
Because $\tilde{v}_i = \tilde{v}_{i-1} + \tilde{v}_{i+1}$, the exact direction-matching equation $F_{\text{new}}(\hat{a}, s; 0) := \det(\tilde{V}_{\text{new}, i}, \tilde{v}_i) = 0$ has the unique solution
$$s_* = \frac{m'_{i-1}}{m'_{i-1} + m'_i} \in (0, 1), \qquad \text{with positive multiplier } m_{\text{new}, i} = \frac{m'_{i-1} m'_i}{m'_{i-1} + m'_i} > 0,$$
and strictly positive derivative
$$\left.\frac{\partial F_{\text{new}}}{\partial s}\right|_{s=s_*} = \det(\tilde{V}'_i - \tilde{V}'_{i-1},\, \tilde{v}_{i-1} + \tilde{v}_{i+1}) = -(m'_{i-1} + m'_i)\det(\tilde{v}_{i-1}, \tilde{v}_{i+1}) > 0.$$
Since the remaining $n-2$ direction-matching equations at $\varepsilon = 0$ depend only on $\hat{a}$ (independent of $s$) and have invertible Jacobian by Proposition 3.4(1), the full $(n-1) \times (n-1)$ Jacobian $D_u F(u_*, 0)$ is lower block triangular and invertible. By the implicit function theorem, there is a smooth positive direction-matched branch $u(\varepsilon) \to u_*$ for all sufficiently small $\varepsilon > 0$. Along this branch, the new rod has length $\xi_{\varepsilon, i} = \varepsilon \to 0$ and finite cone error $b_i(\xi_\varepsilon) \to \log m_{\text{new}, i}$, while all surviving rods satisfy $\xi_{\varepsilon, j} \to \xi'_j$ and $b_j(\xi_\varepsilon) \to b'_j(\xi')$ (with total span $1$ preserved by choosing $w'_i + \varepsilon < w'_{i+1}$, shortening the adjacent rod by $\varepsilon$, and preserving $\sum \xi_{\varepsilon, j} = 1$). Therefore
$$\mu(C) \le \lim_{\varepsilon \to 0^+} \Psi_C(\xi_\varepsilon) = \Psi_{C'}(\xi').$$
Taking the infimum over $\xi'$ gives $\mu(C) \le \mu(C')$. $\square$

### 4.2 Single-Zero Deletion Monotonicity (Unifying Rules `R1` and `R3`)

**Theorem 4.2 (Single-Zero Deletion Monotonicity).** *Let $C = (\kappa_1, \dots, \kappa_{n-1}) \in \mathcal{D}_n$ ($n \ge 5$) contain an interior zero entry $\kappa_i = 0$ ($2 \le i \le n-2$). Let $C'$ be the length-$(n-2)$ chain obtained by deleting $(v_i, v_{i+1})$ (where $v_{i+1} = -v_{i-1}$) and negating $(v_{i+2}, \dots, v_n)$, which replaces the triple $(\kappa_{i-1}, 0, \kappa_{i+1})$ in $C$ by the single entry $\kappa_{i-1} + \kappa_{i+1}$ in $C'$. Assume $C'$ has degree $1 \le r' = r - 1 \le n - 4$ (which holds automatically whenever $C' \in \mathcal{D}_{n-2}$). Then*
$$\mu(C) \le \mu(C'). \tag{4.2}$$

*Remark.* When $\kappa_{i+1} = 0$ (an adjacent zero pair `(0, 0)`), $\kappa_{i-1} + \kappa_{i+1} = \kappa_{i-1}$, so Theorem 4.2 specializes to zero-pair deletion `R1`: $(\dots, \kappa_{i-1}, 0, 0, \dots) \to (\dots, \kappa_{i-1}, \dots)$. When $\kappa_{i-1} = \pm 1$ and $\kappa_{i+1} = \mp 1$, $\kappa_{i-1} + \kappa_{i+1} = 0$, so Theorem 4.2 specializes to alternating single-zero deletion `R3`: $(\dots, \pm 1, 0, \mp 1, \dots) \to (\dots, 0, \dots)$.

*Proof.* Set $n' = n - 2$, $r' = r - 1$, and $a = i - 1 \in \{1, \dots, n' - 1\}$. In $C'$, the rod $I'_a = (w'_a, w'_{a+1})$ has rod vector $v_a = v_{i-1}$. Fix any $\xi' \in \mathbb{R}^{n'-1}_{>0}$ with $\sum \xi'_j = 1$ (nodes $w'_1 < \dots < w'_{n'}$) and pick any interior point $c \in (w'_a, w'_{a+1})$. Let $\tilde{\omega} = \sum_{k=1}^{n'} \tilde{a}_k \delta_{w'_k}$ ($\tilde{a}_1 = 1$) be the unique positive direction-matched measure for $(C', w', r')$ (Proposition 3.4(1)), with raw Hankel vectors $V^{\text{old}}_j = (H_{r'}(\tilde{\omega}_{(j)}), H_{r'+1}(\tilde{\omega}_{(j)}))$ and normalized vectors $\tilde{V}^{\text{old}}_j = m'_j \tilde{v}'_j$ ($m'_j > 0$).

Define the base measure $\omega_0 := \sum_{k=1}^{n'} \frac{\tilde{a}_k}{(w'_k - c)^2} \delta_{w'_k}$ (so $(t - c)^2 \omega_0 = \tilde{\omega}$). For small $\varepsilon > 0$ and parameters $(S, \alpha) \in \mathbb{R}_{>0} \times \mathbb{R}$, form the $n$-atom measure on the separated nodes $(w'_1, \dots, w'_a, c - \varepsilon, c + \varepsilon, w'_{a+1}, \dots, w'_{n'})$:
$$\omega_\varepsilon := S \omega_0 + a_- \delta_{c - \varepsilon} + a_+ \delta_{c + \varepsilon}, \qquad a_- := \frac{1 + \alpha \varepsilon}{\varepsilon} > 0, \quad a_+ := \frac{1 - \alpha \varepsilon}{\varepsilon} > 0. \tag{4.3}$$
Split Heine's sum for $H_s(\omega_{\varepsilon,(j)})$ ($s \in \{r, r+1\}$) according to whether a subset contains $0$, $1$, or $2$ of the inserted nodes $\{c-\varepsilon, c+\varepsilon\}$:

1. **Rods $j \le a$** (both inserted atoms have sign $+1$):
   - $0$-atom term: $S^s H_s(\omega_{0,(j)})$;
   - $1$-atom term: $a_- S^{s-1} H_{s-1}((t - c + \varepsilon)^2 \omega_{0,(j)}) + a_+ S^{s-1} H_{s-1}((t - c - \varepsilon)^2 \omega_{0,(j)})$. Expanding $(t - c \pm \varepsilon)^2 = (t - c)^2 \pm 2\varepsilon(t - c) + \varepsilon^2$, the $O(1)$ linear-in-$\varepsilon$ perturbations cancel identically because $(1+\alpha\varepsilon)(f(0)+\varepsilon f'(0)) + (1-\alpha\varepsilon)(f(0)-\varepsilon f'(0)) = 2 f(0) + O(\varepsilon^2)$! Thus the $1$-atom term equals $\frac{2}{\varepsilon} S^{s-1} H_{s-1}(\tilde{\omega}_{(j)}) + O(\varepsilon)$;
   - $2$-atom term: $a_- a_+ (2\varepsilon)^2 S^{s-2} H_{s-2}((t - c + \varepsilon)^2(t - c - \varepsilon)^2 \omega_{0,(j)}) = 4 S^{s-2} H_{s-2}((t - c)^4 \omega_{0,(j)}) + O(\varepsilon)$.
   Hence for all $j \le a$,
   $$H_s(\omega_{\varepsilon,(j)}) = \frac{2}{\varepsilon} S^{s-1} H_{s-1}(\tilde{\omega}_{(j)}) + \Bigl(S^s H_s(\omega_{0,(j)}) + 4 S^{s-2} H_{s-2}\bigl((t - c)^4 \omega_{0,(j)}\bigr)\Bigr) + O(\varepsilon). \tag{4.4}$$

2. **Rods $j \ge a + 2$** (both inserted atoms have sign $-1$): the $1$-atom term reverses sign while the $0$-atom and $2$-atom terms keep their signs:
   $$H_s(\omega_{\varepsilon,(j)}) = -\frac{2}{\varepsilon} S^{s-1} H_{s-1}(\tilde{\omega}_{(j-2)}) + \Bigl(S^s H_s(\omega_{0,(j-2)}) + 4 S^{s-2} H_{s-2}\bigl((t - c)^4 \omega_{0,(j-2)}\bigr)\Bigr) + O(\varepsilon). \tag{4.5}$$
   In particular, for every surviving rod $j \notin \{a + 1\}$ the normalized Hankel vector satisfies
   $$\tilde{V}_{\varepsilon, j} = \tilde{V}^{\text{old}}_j + O(\varepsilon) \quad (j \le a), \qquad \tilde{V}_{\varepsilon, j} = -\tilde{V}^{\text{old}}_{j-2} + O(\varepsilon) \quad (j \ge a + 2), \tag{4.6}$$
   independent of $(S, \alpha)$ at $\varepsilon = 0$!

3. **Matching the anti-parallel pair $j = a$ and $j = a + 2$ via Christoffel's identity.** Define the vector $P_a := (H_r(\omega_{0,(a)}), H_{r+1}(\omega_{0,(a)}))$ and $Q_a := (4 H_{r-2}((t-c)^4 \omega_{0,(a)}), 4 H_{r-1}((t-c)^4 \omega_{0,(a)}))$, and let $V_{\varepsilon, j} = (H_r(\omega_{\varepsilon,(j)}), H_{r+1}(\omega_{\varepsilon,(j)}))$. From (4.4)–(4.5), multiplying $\det(V_{\varepsilon, a}, V_{\varepsilon, a+2})$ by $\frac{\varepsilon}{4} S^{1 - 2r}$ gives a real-analytic function $F_{\text{dup}}(\hat{a}, S, \alpha; \varepsilon)$ whose value at $\varepsilon = 0$ is independent of $\alpha$:
   $$F_{\text{dup}}(\hat{a}, S, \alpha; 0) = S \, \det(V^{\text{old}}_a, P_a) + S^{-1} \det(V^{\text{old}}_a, Q_a). \tag{4.7}$$
   By Christoffel's identity [ADN26a, Lemma 5.1], $H_m(\nu) H_m((t-c)^2 \nu) - H_{m+1}(\nu) H_{m-1}((t-c)^2 \nu) = H_m((t-c)\nu)^2$. Applying this first to $(\nu, m) = (\omega_{0,(a)}, r)$ and second to $(\nu, m) = (\tilde{\omega}_{(a)}, r-1)$ yields
   $$\det(V^{\text{old}}_a, P_a) = -H_r\bigl((t - c)\omega_{0,(a)}\bigr)^2, \qquad \det(V^{\text{old}}_a, Q_a) = +4 H_{r-1}\bigl((t - c)\tilde{\omega}_{(a)}\bigr)^2. \tag{4.8}$$
   Crucially, because $c \in (w'_a, w'_{a+1})$, every atom of $(t - c)\omega_{0,(a)}$ has strictly positive weight: for $k \le a$, $(-a_{0,k})(w'_k - c) = a_{0,k}|w'_k - c| > 0$, and for $k > a$, $(+a_{0,k})(w'_k - c) = a_{0,k}|w'_k - c| > 0$; the same holds for $(t-c)\tilde{\omega}_{(a)}$. Since $r' = r - 1 \le n' - 2$ implies $r \le n' - 1 < n'$, Heine's formula guarantees that both determinants in (4.8) are strictly nonzero! Hence (4.7) has a unique positive zero
   $$S_* = \frac{2 \, H_{r-1}\bigl((t - c)\tilde{\omega}_{(a)}\bigr)}{H_r\bigl((t - c)\omega_{0,(a)}\bigr)} > 0, \qquad \left.\frac{\partial F_{\text{dup}}}{\partial S}\right|_{S = S_*, \varepsilon = 0} = -2 H_r\bigl((t - c)\omega_{0,(a)}\bigr)^2 < 0. \tag{4.9}$$

4. **Matching the inserted middle rod $j = a + 1$ via the Wronskian identity.** At $j = a + 1$, the atom at $c - \varepsilon$ has sign $-1$ while $c + \varepsilon$ has sign $+1$. Expanding Heine's sum gives
   $$H_s(\omega_{\varepsilon,(a+1)}) = -2\alpha S^{s-1} H_{s-1}(\tilde{\omega}_{(a)}) + B_{0,s}(\hat{a}, S) + O(\varepsilon), \tag{4.10}$$
   where $B_{0,s}$ is independent of $\alpha$:
   $$B_{0,s} = S^s H_s(\omega_{0,(a)}) - 2 S^{s-1}\left.\frac{d}{dx}\right|_{x=0} H_{s-1}\bigl((t - c + x)^2 \omega_{0,(a)}\bigr) - 4 S^{s-2} H_{s-2}\bigl((t - c)^4 \omega_{0,(a)}\bigr).$$
   Thus $V_{\varepsilon, a+1} = B_0 - 2\alpha \, \mathrm{diag}(S^{r-1}, S^r) V^{\text{old}}_a + O(\varepsilon)$, where $B_0 = (B_{0,r}, B_{0,r+1})$. We determine $\det(\mathrm{diag}(S^{r-1}, S^r) V^{\text{old}}_a,\, B_0)$ directly from the discrete Wronskian identity [ADN26a, Proposition 5.2] at node $w_- = c - \varepsilon$:
   $$\det(V_{\varepsilon, a}, V_{\varepsilon, a+1}) = -2 a_- U_r(\omega_\varepsilon; c - \varepsilon)^2, \qquad U_r(\omega_\varepsilon; x) = \sum_{|S|=r} \prod_{k \in S} a_{\varepsilon, k} |x - w_{\varepsilon, k}| \Delta_S^2.$$
   Splitting the positive sum $U_r(\omega_\varepsilon; c - \varepsilon)$ according to whether $c + \varepsilon \in S$ (using $a_+ |(c + \varepsilon) - (c - \varepsilon)| = 2 + O(\varepsilon)$) gives
   $$U_r(\omega_\varepsilon; c - \varepsilon) = S^r U_r(\omega_0; c) + 2 S^{r-1} U_{r-1}(\tilde{\omega}; c) + O(\varepsilon) > 0.$$
   Comparing the coefficients of $\frac{2}{\varepsilon}$ in $\det(V_{\varepsilon, a}, V_{\varepsilon, a+1})$ yields
   $$\det\bigl(\mathrm{diag}(S^{r-1}, S^r) V^{\text{old}}_a,\, B_0\bigr) = -\bigl(S^r U_r(\omega_0; c) + 2 S^{r-1} U_{r-1}(\tilde{\omega}; c)\bigr)^2 < 0. \tag{4.11}$$
   Passing to normalized coordinates $\tilde{B}_0 := (B_{0,r}/(S^{r-1} H_{r-1}(\tilde{\omega})),\, B_{0,r+1}/(S^r H_r(\tilde{\omega})))$, we obtain $\det(\tilde{V}^{\text{old}}_a, \tilde{B}_0) < 0$. The normalized middle vector is $\frac{2}{\varepsilon} \tilde{V}_{\varepsilon, a+1} = \tilde{B}_0 - 2\alpha \tilde{V}^{\text{old}}_a + O(\varepsilon)$. Because $\det(\tilde{v}_a, \tilde{v}_{a+1}) < 0$ (the target rod $v_{a+1} = v_i$ lies clockwise of $v_a$), the equation $F_{\text{mid}}(\hat{a}, S, \alpha; 0) := \det(\tilde{B}_0 - 2\alpha \tilde{V}^{\text{old}}_a, \tilde{v}_{a+1}) = 0$ has the unique root
   $$\alpha_* = \frac{\det(\tilde{B}_0, \tilde{v}_{a+1})}{2 \det(\tilde{V}^{\text{old}}_a, \tilde{v}_{a+1})} \in \mathbb{R}, \qquad \left.\frac{\partial F_{\text{mid}}}{\partial \alpha}\right|_{\varepsilon=0} = -2 \det(\tilde{V}^{\text{old}}_a, \tilde{v}_{a+1}) > 0.$$
   Writing $\tilde{B}_0 - 2\alpha_* \tilde{V}^{\text{old}}_a = \lambda \tilde{v}_{a+1}$ and taking $\det(\tilde{V}^{\text{old}}_a, \cdot)$ gives $\lambda \det(\tilde{V}^{\text{old}}_a, \tilde{v}_{a+1}) = \det(\tilde{V}^{\text{old}}_a, \tilde{B}_0) < 0$, forcing $\lambda > 0$ (exact positive ray match).

5. **Implicit function theorem and limit of $\Psi_C$.** Collect the $n - 1 = n' + 1$ real-analytic equations $F = (F_{\text{old}}, F_{\text{dup}}, F_{\text{mid}}) = 0$ in the $n' + 1$ unknowns $u = (\hat{a}, S, \alpha)$:
   - $F_{\text{old}}$ matches the $n' - 1$ surviving directions $j \in \{1, \dots, a\} \cup \{a+3, \dots, n-1\}$; at $\varepsilon = 0$ it depends only on $\hat{a}$ with invertible Jacobian (Proposition 3.4(1));
   - $F_{\text{dup}}$ matches $j = a + 2$ to $j = a$; at $\varepsilon = 0$ it is independent of $\alpha$ and has $\partial_S F_{\text{dup}} < 0$ by (4.9);
   - $F_{\text{mid}}$ matches $j = a + 1$ to $\tilde{v}_{a+1}$; at $\varepsilon = 0$ it has $\partial_\alpha F_{\text{mid}} > 0$.
   Thus $D_u F(u_*, 0)$ is lower block triangular and invertible. By the implicit function theorem, there exists a unique smooth branch $u(\varepsilon) \to u_*$ of exact positive direction-matched measures for all small $\varepsilon > 0$. Along this branch, the total rod-length span remains $w'_{n'} - w'_1 = 1$, and:
   - Every unmodified rod $j \notin \{a, a+1, a+2\}$ has $\xi_{\varepsilon, j} = \xi'_j$ and $b_j(\xi_\varepsilon) \to b'_j(\xi')$;
   - The two pieces of the split rod $I'_a$ have lengths $\xi_{\varepsilon, a} = c - \varepsilon - w'_a$ and $\xi_{\varepsilon, a+2} = w'_{a+1} - c - \varepsilon$, both with cone errors converging to $b'_a(\xi')$, so $\xi_{\varepsilon, a} b_a + \xi_{\varepsilon, a+2} b_{a+2} \to \xi'_a b'_a(\xi')$;
   - The inserted rod $I_{a+1} = (c - \varepsilon, c + \varepsilon)$ has length $\xi_{\varepsilon, a+1} = 2\varepsilon$ and multiplier $m_{\varepsilon, a+1} = \frac{\varepsilon}{2}\lambda + O(\varepsilon^2)$, so
     $$\xi_{\varepsilon, a+1} b_{a+1}(\xi_\varepsilon) = 2\varepsilon \log\left(\frac{\varepsilon \lambda}{2} + O(\varepsilon^2)\right) \longrightarrow 0 \qquad \text{as } \varepsilon \to 0^+.$$
   Summing over all rods yields $\mu(C) \le \lim_{\varepsilon \to 0^+} \Psi_C(\xi_\varepsilon) = \Psi_{C'}(\xi')$, and taking the infimum over $\xi'$ proves $\mu(C) \le \mu(C')$. $\square$

---

## 5. Exact Finite Reduction to $n \le 9$ via the $300$-State DAG

We say that a chain $\kappa \in \mathcal{D}_n$ admits a **safe reduction** if it admits at least one of the following three moves whose image $\kappa'$ remains inside $\mathcal{D}$:
- **`R1` (Zero-pair deletion):** $(\dots, 0, 0, \dots) \to (\dots, \dots)$ ($n \to n - 2$, special case of Theorem 4.2);
- **`R2` (Safe $\pm 1$-deletion):** deleting $\kappa_i = \sigma \in \{-1, +1\}$ when neither existing neighbor equals $-\sigma$, updating neighbors by $\kappa_{i\pm 1} \mapsto \kappa_{i\pm 1} - \sigma \in \{-1, 0, 1\}$ ($n \to n - 1$, Theorem 4.1);
- **`R3` (Safe alternating single-zero deletion):** $(\dots, 1, 0, -1, \dots) \to (\dots, 0, \dots)$ or $(\dots, -1, 0, 1, \dots) \to (\dots, 0, \dots)$ ($n \to n - 2$, Theorem 4.2).

Observe that each of `R1`, `R2`, `R3` deletes rod vectors from the interior of $D(v_0, v_n)$ (preserving the end $v_0, \pm v_n$ up to an $\mathrm{SL}_2(\mathbb{Z})$ basis change if $i = 1$ in `R2`), preserves $\kappa' \in \{-1, 0, 1\}^{n'-1}$, and hence maps $\mathcal{D}_n \to \mathcal{D}_{n-1} \cup \mathcal{D}_{n-2}$ (with $1 \le r' \le n'-2$ automatically by Lemma 2.1(3)) while satisfying $\mu(\kappa) \le \mu(\kappa')$ by Theorems 4.1 and 4.2.

A chain $\kappa \in \mathcal{D}$ is called **irreducible** if it admits no safe reduction `R1`, `R2`, or `R3`.

**Theorem 5.1 ($300$-State Acyclicity Theorem).** *For every one of the $8$ admissible end vectors $v_n \in \{(\pm 5, \pm 3), (\pm 5, \pm 2)\}$, let $G(v_n)$ be the directed graph whose vertices are tuples $(u, v, p_2, p_1, \mathrm{need})$ with:*
- *$u, v \in D(v_0, v_n) \cap (\mathbb{Z}^2 \setminus \{0\})$ and $\det(u, v) = -1$ ($20$ ordered pairs),*
- *$p_2, p_1 \in \{-1, 0, 1\}$ and $\mathrm{need} \in \{\mathrm{False}, \mathrm{True}\}$ with $\mathrm{need} = \mathrm{False}$ whenever $p_1 = 0$ ($15$ symbol states, giving $20 \times 15 = 300$ vertices),*

*and with a directed edge $(u, v, p_2, p_1, \mathrm{need}) \xrightarrow{x} (v, w, p_1, x, \mathrm{need}')$ for $x \in \{-1, 0, 1\}$ whenever $w = x v - u \in D(v_0, v_n) \setminus \{0\}$, $(p_1, x) \ne (0, 0)$, $p_1 = 0 \implies p_2 x \ne -1$, $\mathrm{need} \implies x = -p_1$, and $\mathrm{need}' = (x \ne 0 \text{ and } p_1 \ne -x)$.*

*Then for all $8$ values of $v_n$:*
1. *$G(v_n)$ is a directed acyclic graph (DAG) whose longest directed path has length exactly $4$ edges.*
2. *Across **all** $n \ge 1$ to infinity, there are exactly $2$ canonical irreducible chains in $\mathcal{D}$:*
   $$\kappa = (1, -1, 1, -1) \quad (n = 5), \qquad \kappa = (1, -1, -1, 1, 1, -1) \quad (n = 7).$$
3. *Consequently, every $\kappa \in \mathcal{D}_n$ with $n \ge 8$ admits at least one safe reduction (`R1`, `R2`, or `R3`) into $\mathcal{D}_{n-1} \cup \mathcal{D}_{n-2}$.*

*Proof.* Every interior transition of an irreducible chain $\kappa \in \mathcal{D}_n$ must follow an edge of $G(v_n)$: $\mathrm{need} = \mathrm{True}$ enforces that a $\pm 1$ not preceded by its opposite must be followed by its opposite (forbidding `R2`), while the remaining conditions forbid `R1` and `R3`. Verified deterministically by Kahn's topological sort in [`verify_all.py`](verify_all.py) (Check 2), all $300$ vertices of $G(v_n)$ are topologically ordered for every one of the $8$ end vectors, with exact maximum path length $4$ edges. Hence the DFS tree of irreducible prefixes starting from $(v_0, v_1) = ((0,1),(1,0))$ is finite (maximum prefix length $5$) and exhaustively yields only the two canonical irreducible chains above at $n = 5$ and $n = 7$. $\square$

**Proposition 5.2 (Exhaustive enumeration for $n \le 10$ and $n = 10$ closure).** *Exhaustive search over all $8$ end vectors in [`verify_all.py`](verify_all.py) (Checks 3 and 6) establishes:*
- *$\mathcal{D}_n = \varnothing$ for $n \le 4$.*
- *The numbers of canonical $D_2$-equivalence classes in $\mathcal{D}_n$ for $n = 5, 6, 7, 8, 9, 10$ are precisely $1, 1, 5, 8, 23, 47$, respectively ($38$ canonical chains for $n \le 9$).*
- *Every one of the $47$ canonical chains in $\mathcal{D}_{10}$ admits a safe reduction (`R1`, `R2`, or `R3`) into either $\mathcal{D}_9$ (all $23$ chains of which are certified $\mu < 0$ in Section 6) or the $3$ certified $\mu < 0$ chains in $\mathcal{D}_8$.*

---

## 6. Rigorous $55$-Digit Krawczyk Interval-Arithmetic Certification ($n \le 9$)

For each of the $38$ canonical chains $\kappa \in \mathcal{D}_5 \cup \dots \cup \mathcal{D}_9$, we certify the sign of $\mu(\kappa)$ using outward-rounded $55$-digit interval arithmetic (`mpmath.iv`, `dps = 55`) and exact dyadic rational turning points $w_k = W_k / 2^{17}$ ($0 = W_1 < W_2 < \dots < W_n = 2^{17}$, $\xi_j = (W_{j+1} - W_j)/2^{17}$, exact in binary floating point).

### Krawczyk Contraction Method

Write $u = (\log a_2, \dots, \log a_n) \in \mathbb{R}^{n-1}$ with $a_1 = 1$, and express the direction-matching system in denominator-free polynomial form:
$$G_j(u) := H_r(\omega_{(j)}) H_{r+1}(\omega) \tilde{v}_j^{(2),\mathrm{num}} - H_{r+1}(\omega_{(j)}) H_r(\omega) \tilde{v}_j^{(1),\mathrm{num}} = 0 \qquad (1 \le j \le n-1), \tag{6.1}$$
where $\tilde{v}_j = (\tilde{v}_j^{(1),\mathrm{num}}/5,\, \tilde{v}_j^{(2),\mathrm{num}}/5)$ has exact integer numerators. Because $\partial P_S(\omega) / \partial u_{k-1} = P_S(\omega)$ if $k \in S$ and $0$ otherwise, the exact analytic Jacobian $DG(u)$ is evaluated directly by Heine sums without finite differences.

Given a rational midpoint $u_0$, an explicit matrix $Y \approx DG(u_0)^{-1}$, and box $\mathbf{u} = u_0 + [-\delta, \delta]^{n-1}$ ($\delta = 10^{-25}$), the **Krawczyk operator** is
$$K(\mathbf{u}) := u_0 - Y G(u_0) + \bigl(I - Y \, DG(\mathbf{u})\bigr)(\mathbf{u} - u_0). \tag{6.2}$$
By Krawczyk's theorem (a direct consequence of the Banach contraction mapping theorem), if $K(\mathbf{u}) \subset \operatorname{int}(\mathbf{u})$ and $\|I - Y \, DG(\mathbf{u})\|_\infty < 1$ in outward-rounded interval arithmetic, then $G(u) = 0$ has a unique exact root $u^* \in \mathbf{u}$.

Evaluating $H_r(\omega)$, $H_{r+1}(\omega)$, and the exact ray multipliers
$$m_j(\mathbf{u}) := \frac{5\bigl(\tilde{V}_j^{(1)}(\mathbf{u}) \tilde{v}_j^{(1),\mathrm{num}} + \tilde{V}_j^{(2)}(\mathbf{u}) \tilde{v}_j^{(2),\mathrm{num}}\bigr)}{(\tilde{v}_j^{(1),\mathrm{num}})^2 + (\tilde{v}_j^{(2),\mathrm{num}})^2}, \qquad b_j(\mathbf{u}) = \log m_j(\mathbf{u})$$
over the entire box $\mathbf{u}$ verifies $H_r(\omega^*) > 0$, $H_{r+1}(\omega^*) > 0$, and $m_j(u^*) > 0$ (exact positive ray match on every rod), and certifies:
- **`POS` ($\mu(\kappa) > 0$):** if $\min_{1 \le j \le n-1} \underline{b_j(\mathbf{u})} > 0$ (by Proposition 3.4(3));
- **`NEG` ($\mu(\kappa) < 0$):** if $\overline{\sum_{j=1}^{n-1} \xi_j b_j(\mathbf{u})} < 0$ (by Proposition 3.4(3)).

### Complete Certified Table of All $38$ Canonical Chains ($n \le 9$)

All $38$ certificates are stored in [`certificates.json`](certificates.json) and independently replayed in [`verify_all.py`](verify_all.py) (Checks 4 and 5), with maximum Krawczyk contraction norm $M_\infty \le 7.5 \times 10^{-23}$ and independent Hankel-matrix determinant agreement $< 10^{-40}$ across all $38$ midpoints.

| # | $n$ | $r$ | Canonical Chain $\kappa$ | $v_n$ | Status | $M_\infty$ | Certified Bound |
|---:|---:|---:|:---|:---:|:---:|---:|:---|
| 1 | 5 | 2 | `(1, -1, 1, -1)` | `(5, -3)` | **POS** | $1.6 \times 10^{-23}$ | $\min_j b_j \ge +0.1534309 > 0$ |
| 2 | 6 | 2 | `(1, -1, 1, 0, 1)` | `(5, -3)` | **POS** | $1.7 \times 10^{-23}$ | $\min_j b_j \ge +0.0900210 > 0$ |
| 3 | 7 | 3 | `(1, 0, 1, -1, 0, -1)` | `(-5, 3)` | **POS** | $3.2 \times 10^{-23}$ | $\min_j b_j \ge +0.0506626 > 0$ |
| 4 | 7 | 3 | `(1, -1, 1, 0, 0, -1)` | `(-5, 3)` | **POS** | $3.7 \times 10^{-23}$ | $\min_j b_j \ge +0.0273846 > 0$ |
| 5 | 7 | 3 | `(1, -1, 0, 0, 1, -1)` | `(-5, 3)` | **POS** | $3.6 \times 10^{-23}$ | $\min_j b_j \ge +0.0641480 > 0$ |
| 6 | 7 | 3 | `(1, -1, 0, -1, -1, 1)` | `(-5, 2)` | **POS** | $3.5 \times 10^{-23}$ | $\min_j b_j \ge +0.0556114 > 0$ |
| 7 | 7 | 3 | `(1, -1, -1, 1, 1, -1)` | `(-5, 3)` | **POS** | $3.3 \times 10^{-23}$ | $\min_j b_j \ge +0.0474357 > 0$ |
| 8 | 8 | 4 | `(1, -1, 0, -1, -1, 0, -1)` | `(5, -2)` | **POS** | $6.7 \times 10^{-23}$ | $\min_j b_j \ge +0.0057930 > 0$ |
| 9 | 8 | 3 | `(1, 0, 1, 1, -1, -1, 1)` | `(-5, 2)` | **POS** | $3.9 \times 10^{-23}$ | $\min_j b_j \ge +0.0016683 > 0$ |
| 10 | 8 | 4 | `(1, -1, -1, 0, -1, 0, -1)` | `(5, -2)` | **POS** | $5.8 \times 10^{-23}$ | $\min_j b_j \ge +0.0189118 > 0$ |
| 11 | 8 | 3 | `(1, -1, 0, 0, 1, 0, 1)` | `(-5, 3)` | **POS** | $3.7 \times 10^{-23}$ | $\min_j b_j \ge +0.0234584 > 0$ |
| 12 | 8 | 3 | `(1, 0, 0, -1, 1, 0, 1)` | `(-5, 3)` | **POS** | $3.9 \times 10^{-23}$ | $\min_j b_j \ge +0.0039556 > 0$ |
| 13 | 8 | 3 | `(1, -1, 1, 0, 0, 0, 1)` | `(-5, 3)` | **NEG** | $4.0 \times 10^{-23}$ | $\Psi(\xi) \le -0.0181146 < 0$ |
| 14 | 8 | 4 | `(1, -1, -1, -1, -1, 1, -1)` | `(5, -3)` | **NEG** | $6.6 \times 10^{-23}$ | $\Psi(\xi) \le -0.0310021 < 0$ |
| 15 | 8 | 3 | `(1, -1, 1, 1, 0, -1, 1)` | `(-5, 2)` | **NEG** | $4.0 \times 10^{-23}$ | $\Psi(\xi) \le -0.0313862 < 0$ |
| 16 | 9 | 3 | `(1, -1, 1, 1, 1, 1, 0, 1)` | `(-5, 2)` | **NEG** | $4.1 \times 10^{-23}$ | $\Psi(\xi) \le -0.0624660 < 0$ |
| 17 | 9 | 3 | `(1, 0, 1, 1, 0, 1, 0, 1)` | `(-5, 2)` | **NEG** | $4.1 \times 10^{-23}$ | $\Psi(\xi) \le -0.0190893 < 0$ |
| 18 | 9 | 4 | `(1, 0, 1, 1, -1, -1, 0, -1)` | `(5, -2)` | **NEG** | $7.5 \times 10^{-23}$ | $\Psi(\xi) \le -0.0304500 < 0$ |
| 19 | 9 | 4 | `(1, 0, 1, 0, 0, -1, 0, -1)` | `(5, -3)` | **NEG** | $6.3 \times 10^{-23}$ | $\Psi(\xi) \le -0.0071225 < 0$ |
| 20 | 9 | 4 | `(1, -1, 1, 1, 0, -1, 0, -1)` | `(5, -2)` | **NEG** | $7.2 \times 10^{-23}$ | $\Psi(\xi) \le -0.0663626 < 0$ |
| 21 | 9 | 4 | `(1, 0, 0, 0, 1, -1, 0, -1)` | `(5, -3)` | **NEG** | $6.5 \times 10^{-23}$ | $\Psi(\xi) \le -0.0335518 < 0$ |
| 22 | 9 | 4 | `(1, -1, 0, 1, 1, -1, 0, -1)` | `(5, -2)` | **NEG** | $6.2 \times 10^{-23}$ | $\Psi(\xi) \le -0.0469808 < 0$ |
| 23 | 9 | 4 | `(1, -1, -1, -1, -1, 1, 0, 1)` | `(5, -3)` | **NEG** | $6.7 \times 10^{-23}$ | $\Psi(\xi) \le -0.0466755 < 0$ |
| 24 | 9 | 4 | `(1, -1, 1, 0, 0, 0, 0, -1)` | `(5, -3)` | **NEG** | $7.1 \times 10^{-23}$ | $\Psi(\xi) \le -0.0610765 < 0$ |
| 25 | 9 | 4 | `(1, 0, 0, -1, 1, 0, 0, -1)` | `(5, -3)` | **NEG** | $7.5 \times 10^{-23}$ | $\Psi(\xi) \le -0.0290872 < 0$ |
| 26 | 9 | 4 | `(1, -1, 0, 0, 1, 0, 0, -1)` | `(5, -3)` | **NEG** | $7.1 \times 10^{-23}$ | $\Psi(\xi) \le -0.0199296 < 0$ |
| 27 | 9 | 4 | `(1, 0, 0, -1, 0, -1, -1, 1)` | `(5, -2)` | **NEG** | $6.9 \times 10^{-23}$ | $\Psi(\xi) \le -0.0222976 < 0$ |
| 28 | 9 | 4 | `(1, -1, -1, 1, 1, 0, 0, -1)` | `(5, -3)` | **NEG** | $6.7 \times 10^{-23}$ | $\Psi(\xi) \le -0.0355789 < 0$ |
| 29 | 9 | 4 | `(1, -1, 0, -1, -1, 0, 0, 1)` | `(5, -2)` | **NEG** | $7.1 \times 10^{-23}$ | $\Psi(\xi) \le -0.0332153 < 0$ |
| 30 | 9 | 4 | `(1, -1, 0, 1, 0, -1, 1, -1)` | `(5, -3)` | **NEG** | $6.9 \times 10^{-23}$ | $\Psi(\xi) \le -0.0707745 < 0$ |
| 31 | 9 | 4 | `(1, -1, 1, 0, -1, -1, -1, 1)` | `(5, -3)` | **NEG** | $6.9 \times 10^{-23}$ | $\Psi(\xi) \le -0.0716785 < 0$ |
| 32 | 9 | 4 | `(1, -1, 0, 0, 0, 0, 1, -1)` | `(5, -3)` | **NEG** | $6.7 \times 10^{-23}$ | $\Psi(\xi) \le -0.0113683 < 0$ |
| 33 | 9 | 4 | `(1, -1, 0, 0, 0, -1, -1, 1)` | `(5, -2)` | **NEG** | $6.7 \times 10^{-23}$ | $\Psi(\xi) \le -0.0141304 < 0$ |
| 34 | 9 | 4 | `(1, -1, -1, 1, 0, 0, 1, -1)` | `(5, -3)` | **NEG** | $6.8 \times 10^{-23}$ | $\Psi(\xi) \le -0.0490847 < 0$ |
| 35 | 9 | 4 | `(1, -1, 0, -1, 0, 0, -1, 1)` | `(5, -2)` | **NEG** | $7.1 \times 10^{-23}$ | $\Psi(\xi) \le -0.0468593 < 0$ |
| 36 | 9 | 4 | `(1, -1, -1, 0, 1, 0, 1, -1)` | `(5, -3)` | **NEG** | $6.9 \times 10^{-23}$ | $\Psi(\xi) \le -0.0465636 < 0$ |
| 37 | 9 | 4 | `(1, -1, -1, 0, 1, -1, -1, 1)` | `(5, -3)` | **NEG** | $6.7 \times 10^{-23}$ | $\Psi(\xi) \le -0.0487978 < 0$ |
| 38 | 9 | 4 | `(1, -1, -1, 0, 0, 1, 1, -1)` | `(5, -3)` | **NEG** | $6.4 \times 10^{-23}$ | $\Psi(\xi) \le -0.0167648 < 0$ |

*(Note: Chain #1 `(1,-1,1,-1)` at $n=5$ is additionally excluded by the block determinant bound $|\det(v_0, v_5)| = 5 \not< 5$ [Aks26, Thm. 5.1], [ADN26b, (6.2)]; our proof does not even need the block bound, since Krawczyk certification proves $\mu \ge +0.1534309 > 0$ directly. Chain #2 `(1,-1,1,0,1)` at $n=6$ reproduces the value $c_* = e^{\mu} \approx 1.0942088$ reported in [ADN26b, Section 6(iii)].)*

---

## 7. Completion of the Proof of Theorem 1.1

*Proof of Theorem 1.1.* Suppose for contradiction that $(M,g)$ is a smooth toric Ricci-flat ALE instanton with end $L(5,2)$. By Section 2 and Lemma 2.1, its chain $\kappa$ belongs to $\mathcal{D}_n$ for some $n \ge 5$, has $1 \le r \le n-2$, and admits a positive direction-matched measure $\omega$ on separated turning points with $b_j(\xi) = 0$ for all $1 \le j \le n-1$. By Proposition 3.4(3), this forces $\mu(\kappa) = 0$.

We prove by cases and strong induction that $\mu(\kappa) \ne 0$ for every $\kappa \in \mathcal{D}$:
- **$n \le 4$:** $\mathcal{D}_n = \varnothing$ (Proposition 5.2).
- **$5 \le n \le 8$:** Up to the $D_2$ symmetries of Lemma 3.5 (which preserve $\mu$), there are $1 + 1 + 5 + 8 = 15$ canonical chains in $\mathcal{D}_5 \cup \dots \cup \mathcal{D}_8$. By Section 6, $12$ have $\mu(\kappa) \ge +0.0016683 > 0$ and $3$ have $\mu(\kappa) \le -0.0181146 < 0$.
- **$n = 9$:** All $23$ canonical chains in $\mathcal{D}_9$ are certified in Section 6 to satisfy $\mu(\kappa) \le -0.0071225 < 0$.
- **$n = 10$:** Every one of the $47$ canonical chains in $\mathcal{D}_{10}$ admits a safe reduction (`R1`, `R2`, or `R3`) to a chain $\kappa' \in \mathcal{D}_8 \cup \mathcal{D}_9$ certified to have $\mu(\kappa') < 0$ (Proposition 5.2); by Theorems 4.1–4.2 and Lemma 3.5, $\mu(\kappa) \le \mu(\kappa') < 0$.
- **$n \ge 11$ (strong induction):** Assume $\mu(\kappa') < 0$ for all $\kappa' \in \mathcal{D}_m$ with $9 \le m < n$. Given any $\kappa \in \mathcal{D}_n$, Theorem 5.1(3) yields a safe reduction (`R1`, `R2`, or `R3`) to $\kappa' \in \mathcal{D}_{n-1} \cup \mathcal{D}_{n-2}$. Since $n - 2 \ge 9$, the inductive hypothesis together with Theorems 4.1–4.2 yields $\mu(\kappa) \le \mu(\kappa') < 0$.

Hence $\mu(\kappa) \ne 0$ for every $\kappa \in \mathcal{D}$, contradicting $\mu(\kappa) = 0$. Thus no smooth toric Ricci-flat ALE instanton has end $L(5,2)$.

Finally, for any toric ALE instanton with $|\Gamma| = 5$, its cross-section $S^3/\Gamma$ is a lens space $L(5, q)$ with $\gcd(5, q) = 1$, which up to diffeomorphism is either $L(5,1)$ or $L(5,2)$ ([ADN26c, Section 2.3]). Having ruled out $L(5,2)$, the end must be $L(5,1)$, so $\Gamma$ is conjugate in $\mathrm{O}(4)$ to a subgroup of $\mathrm{SU}(2)$, and Theorem A of [ADN26c] implies that $(M,g)$ is a multi-Eguchi–Hanson metric with $5$ collinear centres. $\square$

---

## References

- **[ADN26a]** L. Andersson, M. Dahl, and G. Nilsson, *On the Geroch conjecture for toric gravitational instantons*, arXiv:2610.41875 (2026).
- **[ADN26b]** L. Andersson, M. Dahl, and G. Nilsson, *Toric gravitational instantons with four fixed points*, arXiv:2611.05333 (2026).
- **[ADN26c]** L. Andersson, M. Dahl, and G. Nilsson, *On the toric Bando–Kasue–Nakajima conjecture*, arXiv:2611.21430 (2026).
- **[AL25]** B. Araneda and J. Lucietti, *All toric Hermitian ALE gravitational instantons*, J. Geom. Anal. 36 (2026), no. 11, Paper No. 345, arXiv:2510.09291.
- **[Aks26]** S. Aksteiner, *Pure spinor factorization of Belinski–Zakharov solitons and regular gravitational instantons*, arXiv:2611.03750 (2026).
- **[LS26]** M. Li and S. Sun, *Compact toric Einstein four-manifolds*, arXiv:2610.10425 (2026).
