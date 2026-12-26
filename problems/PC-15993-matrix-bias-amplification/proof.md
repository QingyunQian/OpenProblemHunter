# Bias Amplification with Reused Registers for Matrix-Valued Labels (PC-15993)

## Executive Summary and Main Result

We resolve **PC-15993** in the **affirmative**: the Gray-code register-reuse method of Cohen and Cohen (ECCC TR25-179 / CCC 2026) extends completely and dimension-independently from scalar $\{\pm 1\}$ labels to arbitrary complex square matrices $A_s \in \mathbb{C}^{d \times d}$ (in fact, bounded linear operators on an arbitrary complex Hilbert space $\mathcal{H}$) with $\max_{s \in S}\|A_s\|_{\mathrm{op}} \le 1$ and $\|\mathbb{E}_{s \sim S}[A_s]\|_{\mathrm{op}} \le \lambda_0 < 1$, requiring neither self-adjointness, unitarity, reality, nor commutativity. Moreover, the resulting explicit walk family simultaneously achieves the ideal logarithmic walk length $t = O_{\lambda_0}(\log(1/\lambda))$.

> **Theorem 1 (Matrix Operator Bias Amplification with Register Reuse).**
> Let $\lambda_0 \in (0, 1)$ be a fixed constant. There exist an absolute constant $C_\alpha = 122$ (independent of $\lambda_0$, $|S|$, $\lambda$, and dimension) and constants $C_1(\lambda_0), C_2(\lambda_0) > 0$ depending only on $\lambda_0$ such that for every nonempty finite index set $S$ and every target bias $\lambda \in (0, \lambda_0)$, there is a deterministic algorithm running in time $\mathrm{poly}_{\lambda_0}(|S|, 1/\lambda)$ that outputs an explicit multiset $W$ of strings in $S^t$ (independent of the matrices and of the dimension) satisfying:
> 1. **Walk length:** $t \le C_1(\lambda_0)\,\max\!\big(1, \log_2(1/\lambda)\big) = O_{\lambda_0}(\log(1/\lambda))$.
> 2. **Size:**
>    $$|W| \;\le\; C_2(\lambda_0)\,\frac{|S|}{\lambda^{2 + \alpha(\lambda)}}, \qquad \alpha(\lambda) \;\le\; 122\,\frac{\log_2\log_2(4/\lambda)}{\sqrt{\log_2(4/\lambda)}} \;=\; O\!\left(\frac{\log\log(1/\lambda)}{\sqrt{\log(1/\lambda)}}\right).$$
> 3. **Dimension-independent operator bias amplification:** For every complex Hilbert space $\mathcal{H}$ (in particular $\mathcal{H} = \mathbb{C}^d$ for arbitrary finite $d \ge 1$) and every map $f : S \to \mathcal{L}(\mathcal{H})$ with $\max_{s \in S}\|f(s)\|_{\mathrm{op}} \le 1$ and $\big\|\mathbb{E}_{s \sim S}[f(s)]\big\|_{\mathrm{op}} \le \lambda_0$,
>    $$\left\|\mathbb{E}_{(s_1,\dots,s_t) \sim W}\!\big[f(s_1) f(s_2)\cdots f(s_t)\big]\right\|_{\mathrm{op}} \;\le\; \lambda.$$
>    *(Equivalently, the reversed multiset $W^{\mathrm{rev}} = \{(s_t,\dots,s_1) : (s_1,\dots,s_t)\in W\}$ achieves the same bound for $f(s_t)\cdots f(s_1)$.)*

### Overview of Why the Extension Succeeds

The proof merges two frameworks and supplies complete self-contained proofs of all intermediate operator lemmas (including the lemmas deferred to the full version of Cohen–Cohen CCC 2026) in the arbitrary-Hilbert-space setting:

1. **Decoupled Hilbert-space lifting (following Jeronimo–Mittal–Roy–Wigderson 2022).** Instead of letting vertex labels act as a diagonal scalar matrix on $\mathbb{C}[V(G)]$, we act on the tripartite complex Hilbert space $\mathcal{X} = \mathcal{H} \otimes \mathbb{C}[\Lambda]^{\otimes s} \otimes \mathbb{C}[V(G)]$ via the lifted noise operator $\Pi_f = \sum_{g \in V(G)} f(g) \otimes I_{V^{\otimes s}} \otimes |e_g\rangle\langle e_g|$. Because $\widetilde{H} = I_{\mathcal{H}} \otimes A_H \otimes I_W$ and $\dot{G}_i = I_{\mathcal{H}} \otimes R_i$ act trivially on $\mathcal{H}$, all $2^{s+1}$ subspace invariances and contractions in the wide-replacement register decomposition lift verbatim without assuming self-adjointness, unitarity, or commutativity of $f(g)$, with exact operator identities $P^\parallel \Pi_f P^\parallel = \overline{f} \otimes I_{V^{\otimes s}} \otimes P_{W^\parallel}$ and $P_S^\perp \dot{G}_i P_S^\perp = I_{\mathcal{H}} \otimes \Pi_{V_S} \otimes (A_G|_{W^\perp})$.
2. **Exact telescoping norm bound for double-conflict-free words (Theorem 8).** Using an explicit telescoping expansion of $\widehat{w} = \prod_{k=L}^1 (A_k + B_k)$ conditioned on the first and last visits to the all-parallel cloud space $P_0 = P_\emptyset^\vDash$, every interior block $P_0 \widehat{u} P_0$ of length $m \ge 2$ splits cleanly at a unique consecutive pair $(\sigma, \sigma')$ with all cross-terms vanishing identically because $P_0 \le P_{-\{\sigma,\sigma'\}}^\vDash$ and $P_{-\{\sigma,\sigma'\}}^\vDash$ commutes with every letter outside $\{\sigma, \sigma'\}$. This yields the sharp dimension-independent bound $\|\widehat{w}\|_{\mathrm{op}} \le 4(2\omega_H)^{|w|-2}$ whenever $\omega_H \le \tfrac{1}{2}$ and $2\omega_G + \varepsilon \le \omega_H^5$.
3. **Elementary, prime-free explicit expanders and identity-free padding.** To instantiate $G$ on an arbitrary set $S$ (without group structure or an identity element) with exact power-of-$2$ degree and a locally invertible rotation map, we use powers $G_m^k$ of the 8-regular Margulis–Gabber–Galil expander on $\mathbb{Z}_m^2$ (Hoory–Linial–Wigderson 2006, Theorem 8.2), paired with identity-free element duplication to match $n' = m^2$ and the self-contained AGHP powering Cayley expander on $\mathbb{F}_2^M$. This eliminates prime-gap thresholds and yields exact walk length $t = t_0 \cdot \ell = O_{\lambda_0}(\log(1/\omega_H)) \cdot \Theta(\sqrt{\log(1/\lambda)}) = O_{\lambda_0}(\log(1/\lambda))$.

---

## 1. Operator-Valued Wide-Replacement Framework

Let $\mathcal{H}$ be a complex Hilbert space with inner product $\langle \cdot, \cdot \rangle_{\mathcal{H}}$ (conjugate-linear in the first slot, linear in the second) and operator norm $\|T\|_{\mathrm{op}} = \sup_{\|v\|=1}\|Tv\|_{\mathcal{H}}$ on $\mathcal{L}(\mathcal{H})$.

### 1.1 Ingredients and Lifted Hilbert Space

Fix an integer width $s \ge 1$, a finite abelian group $\Lambda$ of size $D = |\Lambda|$, and:
- A $D$-regular undirected multigraph $G$ on finite vertex set $V(G)$ with normalized adjacency matrix $A_G$ and spectral expansion
  $$\omega_G \;\coloneqq\; \max\!\Big\{ |\mu| : \mu \in \mathrm{spec}\big(A_G|_{W^\perp}\big) \Big\} \;=\; \big\|A_G|_{W^\perp}\big\|_{\mathrm{op}},$$
  equipped with a **locally invertible rotation map** $\mathrm{Rot} : V(G) \times \Lambda \to V(G) \times \Lambda$ that is a bijection of the form
  $$\mathrm{Rot}(g, a) \;=\; \big(h(g, a),\; \phi(a)\big),$$
  where $\phi : \Lambda \to \Lambda$ is a fixed bijection independent of $g \in V(G)$ and $A_G e_g = \frac{1}{D}\sum_{a \in \Lambda} e_{h(g, a)}$ for every $g \in V(G)$.
- A $c$-regular undirected Cayley multigraph $H = \mathrm{Cay}(\Lambda^s, C)$ on the product group $\Lambda^s$ with symmetric generating multiset $C = -C$ of size $c = |C|$ and spectral expansion $\omega_H \coloneqq \|A_H|_{(\mathbf{1}_{\Lambda^s})^\perp}\|_{\mathrm{op}}$.
- An arbitrary operator-valued map $f : V(G) \to \mathcal{L}(\mathcal{H})$ satisfying
  $$\max_{g \in V(G)} \|f(g)\|_{\mathrm{op}} \;\le\; 1, \qquad \varepsilon \;\coloneqq\; \left\|\overline{f}\right\|_{\mathrm{op}} \;\coloneqq\; \left\|\frac{1}{|V(G)|}\sum_{g \in V(G)} f(g)\right\|_{\mathrm{op}}.$$

Let $V \coloneqq \mathbb{C}[\Lambda]$ and $W \coloneqq \mathbb{C}[V(G)]$ with standard orthonormal bases $\{e_a : a \in \Lambda\}$ and $\{e_g : g \in V(G)\}$. Define the unit all-ones vectors $\hat{\mathbf{1}}_\Lambda = D^{-1/2}\sum_{a\in\Lambda} e_a$, $\hat{\mathbf{1}}_H = \hat{\mathbf{1}}_\Lambda^{\otimes s}$, and $\hat{\mathbf{1}}_G = |V(G)|^{-1/2}\sum_{g \in V(G)} e_g$. Set
$$\mathcal{X} \;\coloneqq\; \mathcal{H} \otimes V^{\otimes s} \otimes W \;\cong\; \mathcal{H} \otimes \mathbb{C}[\Lambda^s] \otimes \mathbb{C}[V(G)].$$

Decompose each register copy $V_i \cong V$ ($i \in [s] = \{1,\dots,s\}$) and $W$ orthogonally as $V_i = V_i^\parallel \oplus V_i^\perp$ and $W = W^\parallel \oplus W^\perp$, where $V_i^\parallel = \mathrm{span}\{\hat{\mathbf{1}}_\Lambda\}$ and $W^\parallel = \mathrm{span}\{\hat{\mathbf{1}}_G\}$. For every subset $S \subseteq [s]$, define
$$V_S \;\coloneqq\; \bigotimes_{i=1}^s U_i \subseteq V^{\otimes s}, \qquad U_i \;\coloneqq\; \begin{cases} V_i^\perp, & i \in S,\\ V_i^\parallel, & i \notin S. \end{cases}$$
Lifting to $\mathcal{X}$ yields the orthogonal direct-sum decomposition into $2^{s+1}$ closed subspaces:
$$\mathcal{V}_S^\parallel \;\coloneqq\; \mathcal{H} \otimes V_S \otimes W^\parallel, \qquad \mathcal{V}_S^\perp \;\coloneqq\; \mathcal{H} \otimes V_S \otimes W^\perp, \qquad \mathcal{V}_S^\vDash \;\coloneqq\; \mathcal{H} \otimes V_S \otimes W = \mathcal{V}_S^\parallel \oplus \mathcal{V}_S^\perp,$$
$$\mathcal{V}^\parallel \;\coloneqq\; \bigoplus_{S \subseteq [s]} \mathcal{V}_S^\parallel = \mathcal{H} \otimes V^{\otimes s} \otimes W^\parallel, \qquad \mathcal{V}^\perp \;\coloneqq\; \bigoplus_{S \subseteq [s]} \mathcal{V}_S^\perp = \mathcal{H} \otimes V^{\otimes s} \otimes W^\perp, \qquad \mathcal{X} = \mathcal{V}^\parallel \oplus \mathcal{V}^\perp.$$
Denote the orthogonal projections onto $\mathcal{V}_S^\parallel, \mathcal{V}_S^\perp, \mathcal{V}_S^\vDash, \mathcal{V}^\parallel, \mathcal{V}^\perp$ by $P_S^\parallel, P_S^\perp, P_S^\vDash, P^\parallel, P^\perp$, respectively. Notice that $P_S^\vDash = I_{\mathcal{H}} \otimes \Pi_{V_S} \otimes I_W$, where $\Pi_{V_S}$ is the orthogonal projection of $V^{\otimes s}$ onto $V_S$.

### 1.2 Lifted Operators and Walks

Define the linear operators $\widetilde{H}, \dot{G}_i$ ($i \in [s]$), and $\Pi_f$ on $\mathcal{X}$ by extending linearly from simple tensors $v \otimes e_x \otimes e_g$ ($v \in \mathcal{H}$, $x = (x_1,\dots,x_s) \in \Lambda^s$, $g \in V(G)$):
1. **Intra-cloud operator:** $\widetilde{H} \coloneqq I_{\mathcal{H}} \otimes A_H \otimes I_W$, where $(A_H e_x) = \frac{1}{|C|}\sum_{c \in C} e_{x+c}$.
2. **Inter-cloud rotation operator ($i \in [s]$):** $\dot{G}_i \coloneqq I_{\mathcal{H}} \otimes R_i$, where
   $$R_i(e_x \otimes e_g) \;\coloneqq\; e_{(x_{-i},\,\phi(x_i))} \otimes e_{h(g, x_i)},$$
   with $(x_{-i}, a)$ denoting the tuple obtained from $x$ by replacing its $i$-th coordinate with $a$.
3. **Matrix-valued noise operator:** $\Pi_f(v \otimes e_x \otimes e_g) \coloneqq \big(f(g)\,v\big) \otimes e_x \otimes e_g$, equivalently
   $$\Pi_f \;=\; \sum_{g \in V(G)} f(g) \otimes I_{V^{\otimes s}} \otimes |e_g\rangle\langle e_g|.$$

For each letter $\sigma \in [s]$, define the single-step operator $\widehat{\sigma} \coloneqq \Pi_f \dot{G}_\sigma \widetilde{H}$. For a word $w = (\sigma_L, \dots, \sigma_1) \in [s]^L$ of length $L \ge 0$ (read right-to-left in operator composition), define
$$\widehat{w} \;\coloneqq\; \widehat{\sigma}_L \widehat{\sigma}_{L-1} \cdots \widehat{\sigma}_1 \qquad (\widehat{\emptyset} \coloneqq I_{\mathcal{X}}).$$

Given $w = (\sigma_L, \dots, \sigma_1) \in [s]^L$, define the **$w$-guided wide-replacement walk multiset** $\mathcal{W}(G, H, w) \subseteq V(G)^L$ of size $|V(G)| \cdot |\Lambda^s| \cdot |C|^L$ as follows: for each tuple $(g_0, x_0, c_1, \dots, c_L) \in V(G) \times \Lambda^s \times C^L$, set for $j = 1, \dots, L$:
$$\tilde{x}_j \coloneqq x_{j-1} + c_j \in \Lambda^s, \qquad g_j \coloneqq h\big(g_{j-1}, (\tilde{x}_j)_{\sigma_j}\big), \qquad x_j \coloneqq \big((\tilde{x}_j)_{-\sigma_j},\; \phi((\tilde{x}_j)_{\sigma_j})\big),$$
and record the cloud sequence $(g_L, g_{L-1}, \dots, g_1) \in V(G)^L$.

> **Proposition 2 (Exact Matrix Walk Identity).**
> For every word $w = (\sigma_L, \dots, \sigma_1) \in [s]^L$,
> $$\left\|\mathbb{E}_{(g_L,\dots,g_1) \sim \mathcal{W}(G, H, w)}\!\big[f(g_L) f(g_{L-1})\cdots f(g_1)\big]\right\|_{\mathrm{op}} \;\le\; \|\widehat{w}\|_{\mathrm{op}}.$$

*Proof.* By induction on $k \in \{0, 1, \dots, L\}$, we have for every $v \in \mathcal{H}$, $x_0 \in \Lambda^s$, $g_0 \in V(G)$:
$$\widehat{\sigma}_k \cdots \widehat{\sigma}_1 (v \otimes e_{x_0} \otimes e_{g_0}) \;=\; \mathbb{E}_{(c_1,\dots,c_k) \sim C^k}\!\Big[\big(f(g_k)\cdots f(g_1)\,v\big) \otimes e_{x_k} \otimes e_{g_k}\Big].$$
The base case $k = 0$ is trivial. Assuming the identity for $k - 1$, applying $\widetilde{H}$ shifts $x_{k-1} \mapsto \tilde{x}_k = x_{k-1} + c_k$ averaged over $c_k \sim C$, applying $\dot{G}_{\sigma_k}$ maps $e_{\tilde{x}_k} \otimes e_{g_{k-1}} \mapsto e_{x_k} \otimes e_{g_k}$, and applying $\Pi_f$ multiplies the $\mathcal{H}$-component on the left by $f(g_k)$, establishing the step $k$.

Now let $u, v \in \mathcal{H}$ be arbitrary unit vectors. Then $u \otimes \hat{\mathbf{1}}_H \otimes \hat{\mathbf{1}}_G$ and $v \otimes \hat{\mathbf{1}}_H \otimes \hat{\mathbf{1}}_G$ are unit vectors in $\mathcal{X}$. Summing the inductive identity over $(g_0, x_0) \in V(G) \times \Lambda^s$ and taking the inner product gives:
$$\begin{aligned}
\big\langle u \otimes \hat{\mathbf{1}}_H \otimes \hat{\mathbf{1}}_G,\; \widehat{w}(v \otimes \hat{\mathbf{1}}_H \otimes \hat{\mathbf{1}}_G)\big\rangle_{\mathcal{X}}
&= \frac{1}{|V(G)|\,|\Lambda^s|}\sum_{g_0, x_0} \mathbb{E}_{(c_1,\dots,c_L) \sim C^L}\!\Big\langle u \otimes \mathbf{1}_H \otimes \mathbf{1}_G,\; \big(f(g_L)\cdots f(g_1)\,v\big)\otimes e_{x_L}\otimes e_{g_L}\Big\rangle \\
&= \Big\langle u,\; \mathbb{E}_{(g_L,\dots,g_1)\sim \mathcal{W}(G,H,w)}\!\big[f(g_L)\cdots f(g_1)\big]\,v\Big\rangle_{\mathcal{H}}.
\end{aligned}$$
Taking the supremum over all unit vectors $u, v \in \mathcal{H}$ yields the claimed bound. $\blacksquare$

*(Remark: Writing the recorded tuple as $(g_L, \dots, g_1)$ matches left-to-right matrix products $f(s_1)\cdots f(s_L)$ along the tuple; recording $(g_1, \dots, g_L)$ instead matches right-to-left products $f(s_L)\cdots f(s_1)$ identically.)*

---

## 2. Lifted Subspace Properties for Arbitrary Complex Hilbert Spaces

We now establish the complete matrix-valued generalizations of Lemmas 6, 8, and 9 of Cohen–Cohen (CCC 2026) on $\mathcal{X} = \mathcal{H} \otimes V^{\otimes s} \otimes W$.

> **Lemma 3 (Action of $\widetilde{H}$).**
> For every $S \subseteq [s]$:
> 1. $\widetilde{H}(\mathcal{V}_S^\parallel) \subseteq \mathcal{V}_S^\parallel$ and $\widetilde{H}(\mathcal{V}_S^\perp) \subseteq \mathcal{V}_S^\perp$ (hence $\widetilde{H}$ commutes with $P_S^\parallel, P_S^\perp, P_S^\vDash, P^\parallel, P^\perp$).
> 2. $\widetilde{H}|_{\mathcal{V}_\emptyset^\vDash} = I_{\mathcal{V}_\emptyset^\vDash}$.
> 3. For every $S \neq \emptyset$ and every $z \in \mathcal{V}_S^\vDash$, $\|\widetilde{H} z\|_{\mathcal{X}} \le \omega_H \|z\|_{\mathcal{X}}$.
> 4. $\widetilde{H}$ commutes with $\Pi_f$: $\widetilde{H}\Pi_f = \Pi_f \widetilde{H}$, and $\|\widetilde{H}\|_{\mathrm{op}} \le 1$.

*Proof.* For each $c = (c_1, \dots, c_s) \in C \subseteq \Lambda^s$, the translation operator $L_c$ on $V^{\otimes s}$ factors as $L_c = L_{c_1} \otimes \cdots \otimes L_{c_s}$. On each register $V_i$, $L_{c_i}$ is unitary and fixes $\hat{\mathbf{1}}_\Lambda$, so $L_{c_i}(V_i^\parallel) = V_i^\parallel$ and $L_{c_i}(V_i^\perp) = V_i^\perp$. Hence $L_c(V_S) = V_S$ for every $S \subseteq [s]$, and averaging over $c \in C$ gives $A_H(V_S) \subseteq V_S$. Because $A_H$ is self-adjoint (as $C = -C$) and preserves every $V_S$, it commutes with $\Pi_{V_S}$. Tensoring with $I_{\mathcal{H}}$ and $I_W$ yields (1), and since $A_H \hat{\mathbf{1}}_H = \hat{\mathbf{1}}_H$, we get (2). For $S \neq \emptyset$, $V_S$ is orthogonal to $V_\emptyset = \mathrm{span}\{\hat{\mathbf{1}}_H\}$, so $\|A_H|_{V_S}\|_{\mathrm{op}} \le \|A_H|_{(\mathbf{1}_{\Lambda^s})^\perp}\|_{\mathrm{op}} = \omega_H$, and tensoring with $I_{\mathcal{H}}$ and $I_W$ gives (3). Finally, $\widetilde{H} = I_{\mathcal{H}} \otimes A_H \otimes I_W$ acts nontrivially only on $V^{\otimes s}$, while $\Pi_f = \sum_{g} f(g) \otimes I_{V^{\otimes s}} \otimes |e_g\rangle\langle e_g|$ acts as $I_{V^{\otimes s}}$ on $V^{\otimes s}$, so $\widetilde{H}\Pi_f = \Pi_f\widetilde{H}$. $\blacksquare$

> **Lemma 4 (Action of $\Pi_f$).**
> For every operator-valued function $f : V(G) \to \mathcal{L}(\mathcal{H})$ with $\max_g \|f(g)\|_{\mathrm{op}} \le 1$ and $\|\overline{f}\|_{\mathrm{op}} \le \varepsilon$:
> 1. $\|\Pi_f\|_{\mathrm{op}} = \max_{g \in V(G)} \|f(g)\|_{\mathrm{op}} \le 1$.
> 2. $\Pi_f$ commutes with $P_S^\vDash$ for every $S \subseteq [s]$ (in particular $\Pi_f(\mathcal{V}_S^\vDash) \subseteq \mathcal{V}_S^\vDash$).
> 3. $P^\parallel \Pi_f P^\parallel = \overline{f} \otimes I_{V^{\otimes s}} \otimes P_{W^\parallel}$, and hence for every $z \in \mathcal{V}^\parallel$,
>    $$\|P^\parallel \Pi_f z\|_{\mathcal{X}} \;\le\; \varepsilon\,\|z\|_{\mathcal{X}}.$$

*Proof.* (1) Since the subspaces $\mathcal{H} \otimes V^{\otimes s} \otimes \mathbb{C}e_g$ ($g \in V(G)$) are pairwise orthogonal and invariant under $\Pi_f$, $\|\Pi_f\|_{\mathrm{op}} = \max_g \|f(g) \otimes I_{V^{\otimes s}}\|_{\mathrm{op}} = \max_g \|f(g)\|_{\mathrm{op}} \le 1$. (2) Because $\Pi_f$ acts as $I_{V^{\otimes s}}$ on $V^{\otimes s}$ and $P_S^\vDash = I_{\mathcal{H}} \otimes \Pi_{V_S} \otimes I_W$ acts nontrivially only on $V^{\otimes s}$, they commute identically. (3) Let $z \in \mathcal{V}^\parallel = \mathcal{H} \otimes V^{\otimes s} \otimes W^\parallel$. Then $z = u \otimes \hat{\mathbf{1}}_G$ for a unique $u \in \mathcal{H} \otimes V^{\otimes s}$ with $\|u\| = \|z\|$. Expanding $u = \sum_\alpha v_\alpha \otimes \psi_\alpha$ (finite sum on dense algebraic tensor product, extended continuously if $\mathcal{H}$ is infinite-dimensional):
$$\Pi_f(u \otimes \hat{\mathbf{1}}_G) \;=\; \frac{1}{\sqrt{|V(G)|}}\sum_{g \in V(G)} \sum_\alpha (f(g)\,v_\alpha)\otimes \psi_\alpha \otimes e_g.$$
Applying $P^\parallel = I_{\mathcal{H} \otimes V^{\otimes s}} \otimes |\hat{\mathbf{1}}_G\rangle\langle \hat{\mathbf{1}}_G|$ and using $\langle \hat{\mathbf{1}}_G, e_g \rangle = |V(G)|^{-1/2}$ yields
$$P^\parallel \Pi_f(u \otimes \hat{\mathbf{1}}_G) \;=\; \left(\frac{1}{|V(G)|}\sum_{g \in V(G)} \sum_\alpha (f(g)\,v_\alpha)\otimes \psi_\alpha\right)\otimes \hat{\mathbf{1}}_G \;=\; \big((\overline{f}\otimes I_{V^{\otimes s}})u\big)\otimes \hat{\mathbf{1}}_G.$$
Hence $\|P^\parallel \Pi_f z\|_{\mathcal{X}} = \|(\overline{f}\otimes I_{V^{\otimes s}})u\| \le \|\overline{f}\|_{\mathrm{op}}\,\|u\| \le \varepsilon\,\|z\|_{\mathcal{X}}$. $\blacksquare$

For $S \subseteq [s]$ and $i \in [s]$, set $\mathcal{V}_{S \pm i}^\perp \coloneqq \mathcal{V}_{S \setminus \{i\}}^\perp \oplus \mathcal{V}_{S \cup \{i\}}^\perp$.

> **Lemma 5 (Action of $\dot{G}_i$).**
> For every $i \in [s]$:
> 1. $\dot{G}_i$ is unitary on $\mathcal{X}$ (in particular $\|\dot{G}_i\|_{\mathrm{op}} = 1$).
> 2. For every $S \subseteq [s]$, $\dot{G}_i(\mathcal{V}_S^\parallel) = \mathcal{V}_S^\parallel$.
> 3. For every $S \subseteq [s]$, $\dot{G}_i(\mathcal{V}_{S \pm i}^\perp) = \mathcal{V}_{S \pm i}^\perp$.
> 4. For every $S \subseteq [s]$ with $i \notin S$,
>    $$P_S^\perp \dot{G}_i P_S^\perp \;=\; I_{\mathcal{H}} \otimes \Pi_{V_S} \otimes (P_{W^\perp} A_G P_{W^\perp}),$$
>    and consequently $\|P_S^\perp \dot{G}_i z\|_{\mathcal{X}} \le \omega_G\,\|z\|_{\mathcal{X}}$ for every $z \in \mathcal{V}_S^\perp$.

*Proof.* (1) Since $\mathrm{Rot}(g, a) = (h(g, a), \phi(a))$ is a bijection on $V(G) \times \Lambda$, $R_i$ permutes the orthonormal basis $\{e_x \otimes e_g\}$ of $V^{\otimes s} \otimes W$, so $\dot{G}_i = I_{\mathcal{H}} \otimes R_i$ is unitary.

(2) Fix any $a \in \Lambda$. If $h(g_1, a) = h(g_2, a)$, then $\mathrm{Rot}(g_1, a) = (h(g_1, a), \phi(a)) = \mathrm{Rot}(g_2, a)$, so injectivity of $\mathrm{Rot}$ forces $g_1 = g_2$. Since $V(G)$ is finite, $g \mapsto h(g, a)$ is a bijection on $V(G)$ for every $a \in \Lambda$, whence $\sum_{g \in V(G)} e_{h(g, a)} = \sum_{g' \in V(G)} e_{g'}$. Therefore, for every $\psi = \sum_x \psi(x) e_x \in V^{\otimes s}$,
$$R_i(\psi \otimes \hat{\mathbf{1}}_G) \;=\; \frac{1}{\sqrt{|V(G)|}}\sum_{x \in \Lambda^s} \psi(x)\,e_{(x_{-i},\,\phi(x_i))} \otimes \sum_{g \in V(G)} e_{h(g, x_i)} \;=\; \big((I_{V_{-i}} \otimes P_\phi^{(i)})\psi\big) \otimes \hat{\mathbf{1}}_G,$$
where $P_\phi^{(i)}$ is the permutation operator $e_a \mapsto e_{\phi(a)}$ on the $i$-th register $V_i$. Because $P_\phi^{(i)}$ is unitary and fixes $\hat{\mathbf{1}}_\Lambda$, it preserves both $V_i^\parallel$ and $V_i^\perp$; meanwhile $I_{V_{-i}}$ fixes every factor $j \neq i$. Thus $R_i(V_S \otimes W^\parallel) = V_S \otimes W^\parallel$, and tensoring with $I_{\mathcal{H}}$ yields $\dot{G}_i(\mathcal{V}_S^\parallel) = \mathcal{V}_S^\parallel$.

(3) By (1) and (2), $\dot{G}_i(\mathcal{V}^\parallel) = \mathcal{V}^\parallel$ and hence $\dot{G}_i(\mathcal{V}^\perp) = \mathcal{V}^\perp$. Moreover, $R_i$ acts as the identity on all tensor factors $V_j$ ($j \neq i$), so $\dot{G}_i$ preserves $\mathcal{V}_{S\setminus\{i\}}^\vDash \oplus \mathcal{V}_{S\cup\{i\}}^\vDash = \mathcal{H} \otimes (V_i \otimes \bigotimes_{j \neq i} U_j) \otimes W$. Intersecting these two invariant subspaces gives $\dot{G}_i(\mathcal{V}_{S \pm i}^\perp) = \mathcal{V}_{S \pm i}^\perp$.

(4) Suppose $i \notin S$. Write $V_S = V_i^\parallel \otimes U_{-i}$ (up to factor ordering), where $U_{-i} = \bigotimes_{j \neq i} U_j$. On the $i$-th register and $W$, for any $g \in V(G)$:
$$(P_{V_i^\parallel} \otimes I_W)\,R_i\,(\hat{\mathbf{1}}_\Lambda \otimes e_g) \;=\; (|\hat{\mathbf{1}}_\Lambda\rangle\langle \hat{\mathbf{1}}_\Lambda| \otimes I_W)\left(\frac{1}{\sqrt{D}}\sum_{a \in \Lambda} e_{\phi(a)} \otimes e_{h(g, a)}\right) \;=\; \hat{\mathbf{1}}_\Lambda \otimes \left(\frac{1}{D}\sum_{a \in \Lambda} e_{h(g, a)}\right) \;=\; \hat{\mathbf{1}}_\Lambda \otimes (A_G e_g).$$
Since $R_i$ acts as $I_{U_{-i}}$ on $U_{-i}$ and $\dot{G}_i$ acts as $I_{\mathcal{H}}$ on $\mathcal{H}$, projecting on both sides onto $\mathcal{V}_S^\perp = \mathcal{H} \otimes V_S \otimes W^\perp$ yields
$$P_S^\perp \dot{G}_i P_S^\perp \;=\; I_{\mathcal{H}} \otimes \Pi_{V_S} \otimes (P_{W^\perp} A_G P_{W^\perp}).$$
Since $\|P_{W^\perp} A_G P_{W^\perp}\|_{\mathrm{op}} = \omega_G$, we obtain $\|P_S^\perp \dot{G}_i z\|_{\mathcal{X}} \le \omega_G\,\|z\|_{\mathcal{X}}$ for all $z \in \mathcal{V}_S^\perp$. $\blacksquare$

---

## 3. Pairwise Contraction, Double-Conflict-Free Words, and Matrix Register-Reuse Theorem

For distinct $\sigma, \sigma' \in [s]$, define the subspace independent of registers $\sigma$ and $\sigma'$:
$$\mathcal{V}_{-\{\sigma,\sigma'\}}^\vDash \;\coloneqq\; \bigoplus_{\substack{S \subseteq [s]\\ \sigma,\sigma' \notin S}} \mathcal{V}_S^\vDash,$$
with orthogonal projection $P_{-\{\sigma,\sigma'\}}^\vDash = \sum_{S : \sigma,\sigma' \notin S} P_S^\vDash$. Notice that $P_{-\{\sigma,\sigma'\}}^\vDash$ acts as $P_{V_\sigma^\parallel} \otimes P_{V_{\sigma'}^\parallel}$ on registers $\sigma, \sigma'$ and as the identity on $\mathcal{H}$, $W$, and all registers $j \notin \{\sigma, \sigma'\}$.

> **Lemma 6 (Consecutive Unique-Register Contraction).**
> For any distinct $\sigma, \sigma' \in [s]$,
> $$\left\| P_{-\{\sigma,\sigma'\}}^\vDash\,\dot{G}_\sigma \widetilde{H}\Pi_f \dot{G}_{\sigma'}\,P_{-\{\sigma,\sigma'\}}^\vDash \right\|_{\mathrm{op}} \;\le\; \sqrt{\omega_G^2 + (\omega_G + \varepsilon)^2} \;\le\; 2\omega_G + \varepsilon.$$

*Proof.* Set $P \coloneqq P_{-\{\sigma,\sigma'\}}^\vDash$ and let $z \in \mathrm{Range}(P)$ be an arbitrary unit vector. Decompose $z = z^\parallel + z^\perp$ orthogonally, where $z^\parallel = P^\parallel z \in \bigoplus_{\sigma,\sigma'\notin S} \mathcal{V}_S^\parallel$ and $z^\perp = P^\perp z \in \bigoplus_{\sigma,\sigma'\notin S} \mathcal{V}_S^\perp$, so $\|z^\parallel\|^2 + \|z^\perp\|^2 = 1$.

*Action on $z^\perp$.* For each $S$ with $\sigma, \sigma' \notin S$, Lemma 5(3) gives $\dot{G}_{\sigma'}(\mathcal{V}_S^\perp) \subseteq \mathcal{V}_S^\perp \oplus \mathcal{V}_{S\cup\{\sigma'\}}^\perp$, and Lemma 5(4) gives $\|P_S^\perp \dot{G}_{\sigma'}(P_S^\perp z^\perp)\| \le \omega_G \|P_S^\perp z^\perp\|$. Since the subspaces $\mathcal{V}_S^\perp$ ($S \subseteq [s]$) are pairwise orthogonal, we decompose $\dot{G}_{\sigma'} z^\perp = u_1 + u_2$, where:
- $u_1 \in \bigoplus_{\sigma,\sigma'\notin S} \mathcal{V}_S^\perp$ satisfies $\|u_1\|^2 = \sum_{\sigma,\sigma'\notin S}\|P_S^\perp \dot{G}_{\sigma'} P_S^\perp z^\perp\|^2 \le \omega_G^2 \sum_{\sigma,\sigma'\notin S} \|P_S^\perp z^\perp\|^2 = \omega_G^2 \|z^\perp\|^2$, so $\|u_1\| \le \omega_G \|z^\perp\|$;
- $u_2 \in \bigoplus_{\sigma \notin S,\, \sigma' \in S} \mathcal{V}_S^\perp \subseteq \bigoplus_{\sigma' \in S} \mathcal{V}_S^\vDash$.

Observe that $\Pi_f$ preserves every $\mathcal{V}_S^\vDash$ (Lemma 4(2)), $\widetilde{H}$ preserves every $\mathcal{V}_S^\vDash$ (Lemma 3(1)), and because $\sigma \neq \sigma'$, $\dot{G}_\sigma$ acts as the identity on register $\sigma'$ and hence preserves $\bigoplus_{\sigma' \in S} \mathcal{V}_S^\vDash$ (Lemma 5(2)–(3)). Consequently $\dot{G}_\sigma \widetilde{H}\Pi_f u_2 \in \bigoplus_{\sigma' \in S} \mathcal{V}_S^\vDash$, which is orthogonal to $\mathrm{Range}(P) = \bigoplus_{\sigma,\sigma'\notin S} \mathcal{V}_S^\vDash$. Thus $P \dot{G}_\sigma \widetilde{H}\Pi_f u_2 = 0$, and therefore
$$\|P \dot{G}_\sigma \widetilde{H}\Pi_f \dot{G}_{\sigma'} z^\perp\| \;=\; \|P \dot{G}_\sigma \widetilde{H}\Pi_f u_1\| \;\le\; \|u_1\| \;\le\; \omega_G\,\|z^\perp\|.$$

*Action on $z^\parallel$.* By Lemma 5(2), $w \coloneqq \dot{G}_{\sigma'} z^\parallel \in \bigoplus_{\sigma,\sigma'\notin S} \mathcal{V}_S^\parallel$ with $\|w\| = \|z^\parallel\|$. Write $\Pi_f w = (\Pi_f w)^\parallel + (\Pi_f w)^\perp$. By Lemma 4(3), $\|(\Pi_f w)^\parallel\| \le \varepsilon \|w\| = \varepsilon \|z^\parallel\|$. By Lemma 4(2) and Lemma 3(1), $y \coloneqq \widetilde{H}(\Pi_f w)^\perp \in \bigoplus_{\sigma,\sigma'\notin S} \mathcal{V}_S^\perp$ with $\|y\| \le \|(\Pi_f w)^\perp\| \le \|z^\parallel\|$. Applying Lemma 5(3)–(4) to $\dot{G}_\sigma y$ (since $\sigma \notin S$ for every summand in the support of $y$), the component of $\dot{G}_\sigma y$ remaining in $\bigoplus_{\sigma,\sigma'\notin S} \mathcal{V}_S^\perp = \mathrm{Range}(P) \cap \mathcal{V}^\perp$ has norm at most $\omega_G \|y\| \le \omega_G \|z^\parallel\|$, while the component landing in $\bigoplus_{\sigma \in S,\, \sigma'\notin S} \mathcal{V}_S^\perp$ is annihilated by $P$. Hence
$$\|P \dot{G}_\sigma \widetilde{H}\Pi_f \dot{G}_{\sigma'} z^\parallel\| \;\le\; \|(\Pi_f w)^\parallel\| + \|P \dot{G}_\sigma y\| \;\le\; (\varepsilon + \omega_G)\|z^\parallel\|.$$

*Combining.* By the triangle inequality and Cauchy–Schwarz,
$$\|P \dot{G}_\sigma \widetilde{H}\Pi_f \dot{G}_{\sigma'} z\| \;\le\; \omega_G\|z^\perp\| + (\omega_G + \varepsilon)\|z^\parallel\| \;\le\; \sqrt{\omega_G^2 + (\omega_G + \varepsilon)^2} \;\le\; 2\omega_G + \varepsilon. \qquad\blacksquare$$

### 3.1 Explicit Double-Conflict-Free-on-Intervals Words

Recall from Cohen–Cohen (CCC 2026, Definitions 12–13): a word $u \in \Sigma^\star$ is **double-conflict-free (DCF)** if either $|u| < 2$ or there exist two consecutive positions in $u$ whose letters each appear **exactly once** in $u$ (in particular, those two letters are distinct). A word $w$ is **double-conflict-free on intervals** if every contiguous subword of $w$ is DCF.

> **Lemma 7 (Explicit DCF-on-Intervals Words).**
> Define recursively over alphabets $[2r-1] = \{1, \dots, 2r-1\}$ ($r \ge 1$):
> $$w_1 \;\coloneqq\; (1), \qquad w_{2r-1} \;\coloneqq\; w_{2r-3}\,\|\,(2r-2,\, 2r-1)\,\|\,w_{2r-3} \quad (r \ge 2).$$
> Then for every $r \ge 1$, $w_{2r-1}$ has length $\ell(r) = 3 \cdot 2^{r-1} - 2$, can be computed deterministically in $O(\ell(r))$ time, and is double-conflict-free on intervals.

*Proof.* Length: $\ell(1) = 1 = 3 \cdot 2^0 - 2$, and $\ell(r) = 2\ell(r-1) + 2 = 2(3\cdot 2^{r-2} - 2) + 2 = 3 \cdot 2^{r-1} - 2$. We prove by induction on $r$ that every contiguous subword $u$ of $w_{2r-1}$ with $|u| \ge 2$ is DCF. The base case $r = 1$ ($|w_1| = 1$) is vacuous. For $r \ge 2$, write $a = 2r - 2$ and $b = 2r - 1$, noting that neither $a$ nor $b$ appears in $w_{2r-3}$, and $w_{2r-1} = w_{2r-3}\,a\,b\,w_{2r-3}$. Let $u$ be a contiguous subword of $w_{2r-1}$ with $|u| \ge 2$:
- *Case 1:* $u$ lies entirely within the left copy or entirely within the right copy of $w_{2r-3}$. By the induction hypothesis, $u$ is DCF.
- *Case 2:* $u$ contains both $a$ and $b$. Since $a$ and $b$ are consecutive and each appears once in $w_{2r-1}$, they appear consecutively and each once in $u$.
- *Case 3:* $u$ contains $a$ but not $b$. Then $u = v\,a$ where $v$ is a nonempty suffix of $w_{2r-3}$. If $|v| = 1$, then $u = c\,a$ has length $2$ with $c \neq a$, so both letters appear once and are consecutive. If $|v| \ge 2$, by induction $v$ contains two consecutive letters $\sigma, \sigma'$ each appearing once in $v$; since $a \notin w_{2r-3}$, they still appear consecutively and each once in $v\,a$.
- *Case 4:* $u$ contains $b$ but not $a$. Symmetric to Case 3 with $u = b\,v'$ for a nonempty prefix $v'$ of $w_{2r-3}$. $\blacksquare$

### 3.2 Matrix Register-Reuse Norm Bound

> **Theorem 8 (Matrix Register-Reuse Norm Bound).**
> Let $\mathcal{H}$, $G$, $H$, and $f : V(G) \to \mathcal{L}(\mathcal{H})$ be as in Section 1, with $\max_g \|f(g)\|_{\mathrm{op}} \le 1$ and $\|\mathbb{E}_g[f(g)]\|_{\mathrm{op}} \le \varepsilon$. Suppose
> $$\omega_H \;\le\; \frac{1}{2} \qquad \text{and} \qquad \delta \;\coloneqq\; 2\omega_G + \varepsilon \;\le\; \omega_H^5.$$
> Then for every word $w \in [s]^L$ ($L \ge 0$) that is double-conflict-free on intervals,
> $$\|\widehat{w}\|_{\mathrm{op}} \;\le\; 4\,(2\omega_H)^{L - 2}.$$

*Proof.* We proceed by strong induction on $L = |w|$.

*Base cases ($L \in \{0, 1, 2\}$).* Since $\|\Pi_f\|_{\mathrm{op}} \le 1$, $\|\dot{G}_\sigma\|_{\mathrm{op}} = 1$, and $\|\widetilde{H}\|_{\mathrm{op}} \le 1$, we have $\|\widehat{w}\|_{\mathrm{op}} \le 1$ for every word $w$. Because $2\omega_H \le 1$, we have $4(2\omega_H)^{L-2} \ge 4 \ge 1 \ge \|\widehat{w}\|_{\mathrm{op}}$ for all $L \in \{0, 1, 2\}$.

*Inductive step ($L \ge 3$).* Assume the bound holds for all DCF-on-intervals words of length strictly less than $L$, and fix a DCF-on-intervals word $w = (\sigma_L, \dots, \sigma_1) \in [s]^L$.

Set $P_0 \coloneqq P_\emptyset^\vDash$ and $Q_0 \coloneqq I_{\mathcal{X}} - P_0 = \sum_{S \neq \emptyset} P_S^\vDash$. For each $k \in \{1, \dots, L\}$, decompose $\widehat{\sigma}_k = A_k + B_k$, where
$$A_k \;\coloneqq\; \Pi_f \dot{G}_{\sigma_k} \widetilde{H} P_0, \qquad B_k \;\coloneqq\; \Pi_f \dot{G}_{\sigma_k} \widetilde{H} Q_0.$$
By Lemma 3(3), $\|\widetilde{H} Q_0\|_{\mathrm{op}} \le \omega_H$, and hence $\|B_k\|_{\mathrm{op}} \le \omega_H$ for all $k$, while $\|A_k\|_{\mathrm{op}} \le 1$.

Expanding $\widehat{w} = \prod_{k=L}^{1}(A_k + B_k) = \sum_{I \subseteq \{1,\dots,L\}} \prod_{k=L}^{1} C_k(I)$ (with $C_k(I) = A_k$ if $k \in I$ and $B_k$ otherwise) and grouping subsets $I$ by $|I| = 0$, $|I| = 1$, or by their minimum and maximum elements $a = \min(I) < \max(I) = b$ when $|I| \ge 2$ yields the **exact telescoping identity**:
$$\widehat{w} \;=\; B_L \cdots B_1 \;+\; \sum_{a=1}^{L} B_L \cdots B_{a+1} A_a B_{a-1} \cdots B_1 \;+\; \sum_{1 \le a < b \le L} B_L \cdots B_{b+1}\,A_b\,\big(\widehat{\sigma}_{b-1}\cdots \widehat{\sigma}_{a+1}\big)\,A_a\,B_{a-1}\cdots B_1,$$
where empty products denote $I_{\mathcal{X}}$.

For any $1 \le a < b \le L$, substitute $A_b = \Pi_f \dot{G}_{\sigma_b} \widetilde{H} P_0$ and $A_a = \Pi_f \dot{G}_{\sigma_a} \widetilde{H} P_0$ and denote $u \coloneqq (\sigma_{b-1}, \dots, \sigma_a)$ of length $m \coloneqq b - a \in \{1, \dots, L - 1\}$:
$$A_b\,\big(\widehat{\sigma}_{b-1}\cdots \widehat{\sigma}_{a+1}\big)\,A_a \;=\; (\Pi_f \dot{G}_{\sigma_b}\widetilde{H})\,M_{a,b}, \qquad M_{a,b} \;\coloneqq\; P_0\,\widehat{u}\,P_0.$$
For $m = 1$ ($b = a + 1$), we simply use $\|M_{a, a+1}\|_{\mathrm{op}} \le 1$.

Now consider any pair $(a, b)$ with $m = b - a \ge 2$. Since $u$ is a contiguous subword of $w$ of length $m \ge 2$, $u$ is DCF: there exist two consecutive indices $r+1, r$ ($a \le r < b - 1$) such that $\sigma \coloneqq \sigma_{r+1}$ and $\sigma' \coloneqq \sigma_r$ each appear **exactly once** in $u$ (hence $\sigma \neq \sigma'$). Factor $u = u_2\,\sigma\,\sigma'\,u_1$, where $u_1 = (\sigma_{r-1},\dots,\sigma_a)$ and $u_2 = (\sigma_{b-1},\dots,\sigma_{r+2})$ are contiguous subwords of $w$ (hence DCF on intervals) containing neither $\sigma$ nor $\sigma'$, with lengths $\ell_1 = |u_1| \ge 0$ and $\ell_2 = |u_2| \ge 0$ satisfying $\ell_1 + \ell_2 = m - 2 \le L - 3 < L$.

Let $P \coloneqq P_{-\{\sigma,\sigma'\}}^\vDash$. Observe three exact commutation identities:
1. $P_0 = P_0 P = P P_0$ (since $\sigma, \sigma' \notin \emptyset$, so $\mathcal{V}_\emptyset^\vDash \subseteq \mathcal{V}_{-\{\sigma,\sigma'\}}^\vDash$).
2. $P$ commutes with $\widetilde{H}$ and $\Pi_f$ (Lemmas 3(1) and 4(2)).
3. $P$ commutes with $\dot{G}_\tau$ for every $\tau \notin \{\sigma, \sigma'\}$ (since $P$ acts nontrivially only on $V_\sigma \otimes V_{\sigma'}$, whereas $\dot{G}_\tau = I_{\mathcal{H}} \otimes R_\tau$ acts as the identity on all registers $j \neq \tau$).

Because neither $\sigma$ nor $\sigma'$ appears in $u_1$ or $u_2$, $P$ commutes with both $\widehat{u}_2 \Pi_f$ and $\widetilde{H}\widehat{u}_1$. Writing $\widehat{u} = \widehat{u}_2 \Pi_f (\dot{G}_\sigma \widetilde{H}\Pi_f \dot{G}_{\sigma'}) \widetilde{H}\widehat{u}_1$, we obtain the **exact factorization** (all off-block $Q$-terms vanish identically):
$$M_{a,b} \;=\; P_0\,\widehat{u}_2 \Pi_f\,\Big(P\,\dot{G}_\sigma \widetilde{H}\Pi_f \dot{G}_{\sigma'}\,P\Big)\,\widetilde{H}\widehat{u}_1\,P_0.$$
Taking operator norms and applying Lemma 6 and the strong induction hypothesis to $\widehat{u}_1$ and $\widehat{u}_2$ (noting $\ell_1, \ell_2 \le L - 3 < L$):
$$\|M_{a,b}\|_{\mathrm{op}} \;\le\; \|\widehat{u}_2\|_{\mathrm{op}}\cdot \delta \cdot \|\widehat{u}_1\|_{\mathrm{op}} \;\le\; \delta \cdot 4(2\omega_H)^{\ell_2 - 2} \cdot 4(2\omega_H)^{\ell_1 - 2} \;=\; 16\delta\,(2\omega_H)^{m - 6}.$$

Now apply the triangle inequality to the telescoping expansion of $\widehat{w}$. Using $\|B_k\|_{\mathrm{op}} \le \omega_H$, the number of $B_k$ factors in the $(a,b)$ summand is $(L - b) + (a - 1) = L - m - 1$, and for each $m \in \{1,\dots,L-1\}$ there are exactly $L - m$ pairs $(a, b)$ with $b - a = m$:
$$\begin{aligned}
\|\widehat{w}\|_{\mathrm{op}}
&\le \omega_H^L + L\,\omega_H^{L-1} + (L-1)\,\omega_H^{L-2} + \sum_{m=2}^{L-1} (L - m)\,\omega_H^{L-m-1} \cdot 16\delta\,(2\omega_H)^{m-6} \\
&= 4(2\omega_H)^{L-2}\left[ \frac{\omega_H^2 + L\omega_H + (L-1)}{4 \cdot 2^{L-2}} \;+\; \frac{\delta}{4\omega_H^5}\sum_{m=2}^{L-1} (L - m)\,2^{-(L-m)} \right].
\end{aligned}$$
Let us bound both bracketed terms using $L \ge 3$, $\omega_H \le \tfrac{1}{2}$, and $\delta \le \omega_H^5$:
- First term: for $L \ge 3$, the sequences $L/2^{L-2}$ and $(L-1)/2^{L-2}$ are nonincreasing, attaining their maxima at $L = 3$ (values $\tfrac{3}{2}$ and $1$, respectively), and $2^{L-2} \ge 2$. Thus
  $$\frac{\omega_H^2 + L\omega_H + (L-1)}{4 \cdot 2^{L-2}} \;\le\; \frac{\tfrac{1}{4}}{8} + \frac{3 \cdot \tfrac{1}{2}}{8} + \frac{2}{8} \;=\; \frac{1 + 6 + 8}{32} \;=\; \frac{15}{32}.$$
- Second term: substituting $j = L - m \in \{1, \dots, L-2\}$,
  $$\frac{\delta}{4\omega_H^5}\sum_{j=1}^{L-2} \frac{j}{2^j} \;<\; \frac{1}{4}\sum_{j=1}^{\infty} \frac{j}{2^j} \;=\; \frac{1}{4}\cdot 2 \;=\; \frac{1}{2}.$$
Adding the two bounds gives $\frac{15}{32} + \frac{1}{2} = \frac{31}{32} < 1$, whence $\|\widehat{w}\|_{\mathrm{op}} \le 4(2\omega_H)^{L-2}$. This completes the induction. $\blacksquare$

---

## 4. Explicit Expander Building Blocks

We collect four short, completely self-contained building blocks needed to instantiate Theorem 8 deterministically on any finite index set $S$.

### 4.1 Operator Bias Amplification via Expander Walks (Initial Bootstrap)

> **Lemma 9 (Operator Expander Walk Amplification; cf. JMRW 2022, Theorem 3.1).**
> Let $X$ be a $D$-regular undirected multigraph on finite vertex set $V(X)$ with spectral expansion $\lambda(X)$, and let $\mathcal{W}_{t-1}(X)$ be the multiset of all $t$-vertex walks $(x_0, x_1, \dots, x_{t-1})$ on $X$ (size $|V(X)| D^{t-1}$). For every complex Hilbert space $\mathcal{H}$ and every $f : V(X) \to \mathcal{L}(\mathcal{H})$ with $\max_x \|f(x)\|_{\mathrm{op}} \le 1$ and $\|\mathbb{E}_{x \in V(X)}[f(x)]\|_{\mathrm{op}} \le \varepsilon_0$,
> $$\left\|\mathbb{E}_{(x_0,\dots,x_{t-1}) \sim \mathcal{W}_{t-1}(X)}\!\big[f(x_{t-1})\cdots f(x_0)\big]\right\|_{\mathrm{op}} \;\le\; \big(2\lambda(X) + \varepsilon_0\big)^{\lfloor (t-1)/2 \rfloor}.$$

*Proof.* Define $\widetilde{A}_X = I_{\mathcal{H}} \otimes A_X$ and $\Pi_f(v \otimes e_x) = (f(x)v)\otimes e_x$ on $\mathcal{H} \otimes \mathbb{C}[V(X)]$. Exactly as in Proposition 2, $\langle u \otimes \hat{\mathbf{1}}_X, \Pi_f(\widetilde{A}_X \Pi_f)^{t-1}(v \otimes \hat{\mathbf{1}}_X)\rangle = \langle u, \mathbb{E}_{(x_0,\dots,x_{t-1})}[f(x_{t-1})\cdots f(x_0)] v\rangle$, so the left-hand side is at most $\|\Pi_f(\widetilde{A}_X \Pi_f)^{t-1}\|_{\mathrm{op}} \le \|(\widetilde{A}_X\Pi_f)^2\|_{\mathrm{op}}^{\lfloor (t-1)/2\rfloor} \le \|\widetilde{A}_X\Pi_f \widetilde{A}_X\|_{\mathrm{op}}^{\lfloor (t-1)/2\rfloor}$. For any unit vector $z = z^\parallel + z^\perp \in (\mathcal{H} \otimes W^\parallel)\oplus(\mathcal{H}\otimes W^\perp)$, $\widetilde{A}_X z = z^\parallel + \widetilde{A}_X z^\perp$ with $\|\widetilde{A}_X z^\perp\| \le \lambda(X)\|z^\perp\|$. Writing $\Pi_f z^\parallel = (\Pi_f z^\parallel)^\parallel + (\Pi_f z^\parallel)^\perp$ and using $\|(\Pi_f z^\parallel)^\parallel\| \le \varepsilon_0\|z^\parallel\|$ (Lemma 4(3) with $s=0$),
$$\|\widetilde{A}_X \Pi_f \widetilde{A}_X z\| \;\le\; \|(\Pi_f z^\parallel)^\parallel\| + \|\widetilde{A}_X (\Pi_f z^\parallel)^\perp\| + \|\widetilde{A}_X \Pi_f \widetilde{A}_X z^\perp\| \;\le\; (\varepsilon_0 + \lambda(X))\|z^\parallel\| + \lambda(X)\|z^\perp\| \;\le\; 2\lambda(X) + \varepsilon_0. \qquad\blacksquare$$

### 4.2 Identity-Free Multiset Padding

Because $S$ is an arbitrary index set (not a group), we cannot pad with an identity element; instead we duplicate arbitrary existing elements, preserving exact string length and operator norm $\le 1$.

> **Lemma 10 (Identity-Free Padding).**
> Let $U \subseteq S^{t_0}$ be a nonempty multiset of size $N$ with operator bias $\le \varepsilon_1$, and let $N' = N + \Delta$ with $\Delta \ge 0$. Form $U' \subseteq S^{t_0}$ of size $N'$ by adjoining $\Delta$ copies of an arbitrary element $u_* \in U$. Then for every $f : S \to \mathcal{L}(\mathcal{H})$ with $\max_s \|f(s)\|_{\mathrm{op}} \le 1$, the induced map $f(s_1,\dots,s_{t_0}) = f(s_1)\cdots f(s_{t_0})$ satisfies $\max_{u \in U'}\|f(u)\|_{\mathrm{op}} \le 1$ and
> $$\left\|\mathbb{E}_{u \sim U'}[f(u)]\right\|_{\mathrm{op}} \;\le\; \varepsilon_1 + \frac{\Delta}{N'}.$$

*Proof.* Submultiplicativity gives $\|f(u)\|_{\mathrm{op}} \le 1$ for all $u \in S^{t_0}$, and by the triangle inequality,
$$\left\|\frac{1}{N'}\left(\sum_{u \in U} f(u) + \Delta f(u_*)\right)\right\|_{\mathrm{op}} \;\le\; \frac{N}{N'}\,\varepsilon_1 + \frac{\Delta}{N'}\,\|f(u_*)\|_{\mathrm{op}} \;\le\; \varepsilon_1 + \frac{\Delta}{N'}. \qquad\blacksquare$$

### 4.3 Locally Invertible Outer Expanders $G_m^k$ on $\mathbb{Z}_m^2$

> **Fact 11 (Margulis–Gabber–Galil 8-Regular Expanders; Hoory–Linial–Wigderson 2006, Construction 8.1 & Theorem 8.2).**
> For every positive integer $m \ge 1$, let $G_m$ be the $8$-regular undirected multigraph on vertex set $\mathbb{Z}_m \times \mathbb{Z}_m$ (size $m^2$) defined by the eight bijections $\pi_1, \dots, \pi_8 : \mathbb{Z}_m^2 \to \mathbb{Z}_m^2$:
> $$\begin{aligned}
> \pi_1(x,y) &= (x+2y,\, y), & \pi_2(x,y) &= (x-2y,\, y), & \pi_3(x,y) &= (x+2y+1,\, y), & \pi_4(x,y) &= (x-2y-1,\, y),\\
> \pi_5(x,y) &= (x,\, y+2x), & \pi_6(x,y) &= (x,\, y-2x), & \pi_7(x,y) &= (x,\, y+2x+1), & \pi_8(x,y) &= (x,\, y-2x-1),
> \end{aligned}$$
> all computed modulo $m$. Then $G_m$ has spectral expansion
> $$\lambda(G_m) \;\le\; \mu_0 \;\coloneqq\; \frac{5\sqrt{2}}{8} \;<\; 0.88389.$$
> Furthermore, for every integer $k \ge 1$, the $k$-th graph power $G_m^k$ on $\mathbb{Z}_m^2$ is a $D$-regular undirected multigraph with:
> - exact power-of-$2$ degree $D = 8^k = 2^{3k}$ (identifying $[8]^k$ with $\Lambda = \mathbb{F}_2^{3k}$),
> - spectral expansion $\lambda(G_m^k) \le \mu_0^k$,
> - an explicit involutive locally invertible rotation map $\mathrm{Rot}_k(v, a) = (\pi_a(v), \phi_k(a))$ on $\mathbb{Z}_m^2 \times [8]^k$, where $\pi_{(j_1,\dots,j_k)} = \pi_{j_k}\circ\cdots\circ\pi_{j_1}$ and $\phi_k(j_1,\dots,j_k) = (\phi_1(j_k),\dots,\phi_1(j_1))$ with $\phi_1(2i-1)=2i$, $\phi_1(2i)=2i-1$ ($1 \le i \le 4$), computable in $O(k \log m)$ deterministic time.

*Proof of local invertibility and spectrum.* Because $\pi_{2i} = \pi_{2i-1}^{-1}$, we have $\pi_{\phi_k(a)} = \pi_a^{-1}$ for every $a \in [8]^k$, so $\mathrm{Rot}_k(\mathrm{Rot}_k(v, a)) = (\pi_a^{-1}(\pi_a(v)), \phi_k(\phi_k(a))) = (v, a)$. The normalized adjacency matrix $A_{G_m} = \frac{1}{8}\sum_{j=1}^8 P_{\pi_j}$ is real symmetric with $\|A_{G_m}|_{W^\perp}\|_{\mathrm{op}} \le \mu_0$ (for $m=1$, $W^\perp=\{0\}$; for $m \ge 2$, HLW 2006 Theorem 8.2 & Theorem 8.7 bound $|\langle f, A_{G_m} f\rangle| \le \mu_0 \|f\|^2$ for all $f \perp \mathbf{1}$), whence $A_{G_m^k} = (A_{G_m})^k = \frac{1}{8^k}\sum_{a \in [8]^k} P_{\pi_a}$ satisfies $\lambda(G_m^k) = \lambda(G_m)^k \le \mu_0^k$. $\blacksquare$

### 4.4 Inner Cayley Expander $H = \mathrm{Cay}(\mathbb{F}_2^M, C)$ via AGHP Powering

> **Lemma 12 (AGHP Powering Cayley Expander; Alon–Goldreich–Håstad–Peralta 1992).**
> For every pair of positive integers $M, q \ge 1$, there is an explicit symmetric generating multiset $C \subseteq \mathbb{F}_2^M$ of size $c = 2^{2q}$, constructible deterministically in time $O(2^{2q}\,M\,\mathrm{poly}(q))$, such that $H = \mathrm{Cay}(\mathbb{F}_2^M, C)$ satisfies
> $$\lambda(H) \;\le\; \frac{M - 1}{2^q} \;<\; \frac{M}{\sqrt{c}}.$$

*Proof.* Find the lexicographically first monic irreducible polynomial $P(\theta) \in \mathbb{F}_2[\theta]$ of degree $q$ by iterating over all $2^q$ monic degree-$q$ polynomials and testing irreducibility via Rabin's deterministic test ($\gcd(P, \theta^{2^q} - \theta) = P$ and $\gcd(P, \theta^{2^{q/p}} - \theta) = 1$ for every prime $p \mid q$), taking time $O(2^q\,\mathrm{poly}(q))$. Identify $\mathbb{F}_{2^q} = \mathbb{F}_2[\theta]/(P(\theta))$ with $\mathbb{F}_2^q$ in the polynomial basis $\{1, \theta, \dots, \theta^{q-1}\}$, with standard $\mathbb{F}_2$-bilinear inner product $\langle \cdot, \cdot \rangle_{\mathbb{F}_2}$.

Define $C$ to be the multiset of $c = 2^{2q}$ vectors $v(x, y) \in \mathbb{F}_2^M$ indexed by $(x, y) \in \mathbb{F}_{2^q}^2$, with coordinates
$$v(x, y)_j \;\coloneqq\; \langle x^j, y \rangle_{\mathbb{F}_2} \in \mathbb{F}_2 \qquad (0 \le j \le M - 1).$$
Since $-v = v$ in $\mathbb{F}_2^M$, $C$ is automatically symmetric. The eigenvalues of $A_H$ on $\mathbb{C}[\mathbb{F}_2^M]$ are indexed by characters $\alpha = (\alpha_0,\dots,\alpha_{M-1}) \in \mathbb{F}_2^M$:
$$\mu_\alpha \;=\; \mathbb{E}_{(x, y) \in \mathbb{F}_{2^q}^2}\!\big[(-1)^{\langle \alpha, v(x, y)\rangle}\big] \;=\; \mathbb{E}_{x \in \mathbb{F}_{2^q}}\!\Big[\mathbb{E}_{y \in \mathbb{F}_{2^q}}\!\big[(-1)^{\langle p_\alpha(x),\, y\rangle_{\mathbb{F}_2}}\big]\Big], \qquad p_\alpha(x) \;\coloneqq\; \sum_{j=0}^{M-1} \alpha_j x^j \in \mathbb{F}_2[x].$$
For every $\alpha \neq 0$, the inner expectation equals $1$ if $p_\alpha(x) = 0$ and $0$ otherwise. Because $p_\alpha$ is a nonzero polynomial of degree at most $M - 1$ over the field $\mathbb{F}_{2^q}$, it has at most $M - 1$ roots in $\mathbb{F}_{2^q}$. Hence $0 \le \mu_\alpha \le (M - 1)/2^q < M/\sqrt{c}$ for all $\alpha \neq 0$. Enumerating $C$ takes time $O(2^{2q}\,M\,\mathrm{poly}(q))$. $\blacksquare$

---

## 5. Complete Construction and Proof of Theorem 1

Fix a constant $\lambda_0 \in (0, 1)$, a nonempty finite set $S$ (size $N = |S|$), and a target bias $\lambda \in (0, \lambda_0)$. Denote $K \coloneqq \log_2(1/\lambda)$ and fix the absolute threshold
$$K_* \;\coloneqq\; 2^{24}.$$
All numerical constants below use $\mu_0 = 5\sqrt{2}/8$, $\ln(1/\mu_0) > 0.12343$, and $\mu_0^{17} < 0.1227 < \tfrac{1}{8}$.

### 5.1 Two-Stage Bootstrap Subroutines (Stage 1a and Stage 1b)

**Stage 1a (Bias $\lambda_0 \to \tfrac{1}{8}$).**
If $\lambda_0 \le \tfrac{1}{8}$, set $S^{(a)} \coloneqq S$ and $t_a \coloneqq 1$. Otherwise:
- Set $R_0 \coloneqq \lceil 36 / (1 - \lambda_0)^2 \rceil$, duplicate $S$ $R_0$ times (size $R_0 N$), set $m_0 \coloneqq \lceil \sqrt{R_0 N} \rceil$, and pad via Lemma 10 with $\Delta_0 = m_0^2 - R_0 N$ copies of an arbitrary $s_* \in S$ to obtain $\widetilde{S}$ of size $m_0^2$. Since $R_0 N \ge 36$,
  $$\frac{\Delta_0}{m_0^2} \;\le\; \frac{2\sqrt{R_0 N} + 1}{R_0 N} \;\le\; \frac{3}{\sqrt{R_0 N}} \;\le\; \frac{3}{\sqrt{R_0}} \;\le\; \frac{1 - \lambda_0}{2},$$
  so $\mathrm{bias}(\widetilde{S}) \le \tilde{\lambda}_0 \coloneqq \frac{1 + \lambda_0}{2} < 1$.
- Set $k_a \coloneqq \big\lceil \ln(4 / (1 - \tilde{\lambda}_0)) / \ln(1/\mu_0) \big\rceil$ and $X_a \coloneqq G_{m_0}^{k_a}$ on $V(X_a) = \widetilde{S}$, giving degree $D_a = 8^{k_a}$ and $\lambda(X_a) \le \frac{1 - \tilde{\lambda}_0}{4}$, hence $2\lambda(X_a) + \tilde{\lambda}_0 \le \frac{3 + \lambda_0}{4} < 1$.
- Set $t_a \coloneqq 2\big\lceil \ln 8 / \ln(4 / (3 + \lambda_0)) \big\rceil + 1$ and let $S^{(a)} \subseteq S^{t_a}$ be the multiset of all $t_a$-vertex walks on $X_a$ (recorded in reversed vertex order so left-to-right string products match $f(x_{t_a-1})\cdots f(x_0)$).

By Lemma 9, $S^{(a)}$ has operator bias $\le \big(\frac{3+\lambda_0}{4}\big)^{\lfloor (t_a-1)/2\rfloor} \le \frac{1}{8}$, walk length $t_a = O_{\lambda_0}(1)$, and size
$$N_a \;\coloneqq\; |S^{(a)}| \;=\; m_0^2\,D_a^{t_a - 1} \;\le\; C_a(\lambda_0)\,|S|,$$
where $C_a(\lambda_0) = O_{\lambda_0}(1)$ depends only on $\lambda_0$.

**Stage 1b (Bias $\tfrac{1}{8} \to$ arbitrary $\varepsilon_1 \in (0, \tfrac{1}{8})$ with absolute constants).**
- Duplicate $S^{(a)}$ $R_1 \coloneqq 576$ times, set $m_1 \coloneqq \lceil \sqrt{576 N_a} \rceil$, and pad via Lemma 10 with $\Delta_1 = m_1^2 - 576 N_a$ copies of an arbitrary element of $S^{(a)}$ to obtain $\widetilde{S}^{(a)} \subseteq S^{t_a}$ of size $m_1^2$. Since $576 N_a \ge 576$, $\Delta_1 / m_1^2 \le 3/\sqrt{576} = \tfrac{1}{8}$, so $\mathrm{bias}(\widetilde{S}^{(a)}) \le \tfrac{1}{8} + \tfrac{1}{8} = \tfrac{1}{4}$, and $576 N_a \le m_1^2 \le (24\sqrt{N_a} + 1)^2 \le 625 N_a$.
- Take the fixed-power expander $X_b \coloneqq G_{m_1}^{17}$ on $\widetilde{S}^{(a)}$, which has absolute-constant degree $D_b = 8^{17} = 2^{51}$ and $\lambda(X_b) \le \mu_0^{17} < \tfrac{1}{8}$, so $2\lambda(X_b) + \tfrac{1}{4} < \tfrac{1}{2}$.
- Set $t_b(\varepsilon_1) \coloneqq 2\lceil \log_2(1/\varepsilon_1)\rceil + 1$ and let $S_1 \subseteq S^{t_a t_b(\varepsilon_1)}$ be the multiset of all $t_b(\varepsilon_1)$-vertex walks on $X_b$ (concatenating the length-$t_a$ strings in order matching Lemma 9).

By Lemma 9, $S_1$ has operator bias $\le 2^{-\lfloor (t_b(\varepsilon_1)-1)/2\rfloor} \le \varepsilon_1$, walk length $t_0 = t_a \cdot t_b(\varepsilon_1)$, and size
$$N_1 \;=\; m_1^2 \cdot 2^{51(t_b(\varepsilon_1)-1)} \;\in\; \big[576 \cdot 2^{51(t_b(\varepsilon_1)-1)},\; 625 N_a \cdot 2^{51(t_b(\varepsilon_1)-1)}\big].$$

### 5.2 Regime 1: Constant-Scale Target ($\lambda > 2^{-K_*}$, i.e., $K < 2^{24}$)

If $\lambda \ge \frac{1}{8}$, output $W = S^{(a)}$ (length $t_a = O_{\lambda_0}(1)$ and size $\le C_a(\lambda_0)|S|$). If $2^{-K_*} < \lambda < \frac{1}{8}$, run Stage 1a followed by Stage 1b with target $\varepsilon_1 = \lambda$ and output $W = S_1$. Then:
- Operator bias is at most $\lambda$.
- Walk length is $t = t_a (2\lceil K\rceil + 1) \le 3 t_a \max(1, K) = O_{\lambda_0}(\max(1, \log_2(1/\lambda)))$.
- Size is $|W| \le 625 C_a(\lambda_0) \cdot 2^{51 \cdot 2 K_*} \cdot |S| = O_{\lambda_0}(|S|) \le O_{\lambda_0}(|S| / \lambda^{2+\alpha(\lambda)})$, because $K_* = 2^{24}$ is an absolute constant.
- Deterministic runtime is $O(|W|\,t\,\log |W|) = O_{\lambda_0}(|S|\log |S|) = \mathrm{poly}_{\lambda_0}(|S|, 1/\lambda)$.

### 5.3 Regime 2: Asymptotic Target ($\lambda \le 2^{-K_*}$, i.e., $K = \log_2(1/\lambda) \ge 2^{24}$)

Note that $K \ge 2^{24}$ implies $\sqrt{K} \ge 4096$ and $\log_2 K \ge 24$. Execute the following deterministic steps:

1. **DCF word parameters.** Let $r \ge 3$ be the smallest integer such that $\ell \coloneqq 3 \cdot 2^{r-1} - 2 \ge \sqrt{K}$, and set $s \coloneqq 2r - 1$. Construct the explicit DCF-on-intervals word $w = w_{2r-1} \in [s]^\ell$ of Lemma 7. Since $\ell(r) = 2\ell(r-1) + 2$, we have
   $$\sqrt{K} \;\le\; \ell \;<\; 2\sqrt{K} + 2, \qquad \ell \ge 4096, \qquad \ell - 2 \;\ge\; \frac{999}{1000}\ell \;\ge\; \frac{999}{1000}\sqrt{K}.$$
   Moreover, $2^{r-1} = (\ell + 2)/3 < (2\sqrt{K} + 4)/3 < \sqrt{K}$, so $r - 1 < \frac{1}{2}\log_2 K$ and hence
   $$s \;=\; 2r - 1 \;<\; \log_2 K + 1.$$

2. **Inner target expansion.** Define
   $$L_H \;\coloneqq\; 1 + \frac{K + 2}{\ell - 2}, \qquad \omega_H \;\coloneqq\; 2^{-L_H} \;=\; \frac{1}{2}\left(\frac{\lambda}{4}\right)^{\frac{1}{\ell - 2}}.$$
   Because $\ell - 2 < 2\sqrt{K}$, we have $L_H > 1 + \frac{1}{2}\sqrt{K} \ge 2049$, so $\omega_H < 2^{-2049} < \frac{1}{2}$. Because $\ell - 2 \ge \frac{999}{1000}\sqrt{K}$ and $\sqrt{K} \ge 4096$, we have
   $$L_H \;\le\; 1 + \frac{1000}{999}\sqrt{K} + \frac{2000}{999\sqrt{K}} \;\le\; 1.002\,\sqrt{K}.$$

3. **Initial boost and identity-free padding.** Run Stage 1a and Stage 1b with $\varepsilon_1 \coloneqq \frac{1}{4}\omega_H^5 = 2^{-(2 + 5L_H)}$, yielding $S_1 \subseteq S^{t_0}$ of size $N_1$ and operator bias $\le \frac{1}{4}\omega_H^5$, where $t_0 = t_a \cdot t_b$ and
   $$t_b \;=\; 2\lceil 2 + 5 L_H\rceil + 1 \;\in\; [10 L_H + 5,\; 10 L_H + 7].$$
   Notice that **automatically**,
   $$N_1 \;\ge\; 576 \cdot 2^{51(t_b - 1)} \;\ge\; 576 \cdot 2^{51(10 L_H + 4)} \;>\; 144 \cdot 2^{10 L_H} \;=\; 144\,\omega_H^{-10}.$$
   Set $m \coloneqq \lceil \sqrt{N_1} \rceil$ and $n' \coloneqq m^2$. Pad $S_1$ via Lemma 10 with $\Delta = n' - N_1$ copies of an arbitrary element of $S_1$ to obtain $S_2 \subseteq S^{t_0}$ of size $n'$. Since $N_1 > 144\omega_H^{-10} > 4$, we have $n' \le 2 N_1$ and
   $$\frac{\Delta}{n'} \;\le\; \frac{2\sqrt{N_1} + 1}{N_1} \;\le\; \frac{3}{\sqrt{N_1}} \;<\; \frac{3}{12\omega_H^{-5}} \;=\; \frac{1}{4}\omega_H^5.$$
   Hence $S_2$ has operator bias at most
   $$\varepsilon \;\coloneqq\; \frac{1}{4}\omega_H^5 + \frac{1}{4}\omega_H^5 \;=\; \frac{1}{2}\omega_H^5.$$

4. **Outer graph $G$.** Identify $V(G) = \mathbb{Z}_m^2$ bijectively with $S_2$, and set $G \coloneqq G_m^{k_G}$ (Fact 11) where
   $$k_G \;\coloneqq\; \left\lceil \frac{\ln(4/\omega_H^5)}{\ln(1/\mu_0)} \right\rceil \;=\; \left\lceil \frac{5 L_H \ln 2 + \ln 4}{\ln(1/\mu_0)} \right\rceil.$$
   Then $\omega_G = \lambda(G) \le \mu_0^{k_G} \le \frac{1}{4}\omega_H^5$, so the hypothesis of Theorem 8 holds:
   $$2\omega_G + \varepsilon \;\le\; 2\left(\frac{1}{4}\omega_H^5\right) + \frac{1}{2}\omega_H^5 \;=\; \omega_H^5.$$
   The degree of $G$ is $D = 8^{k_G} = 2^{3k_G}$, with $\frac{15\ln 2}{\ln(1/\mu_0)} < 84.24$ and $\frac{3\ln 4}{\ln(1/\mu_0)} + 3 < 36.7$, so since $L_H \ge 2049$,
   $$\log_2 D \;=\; 3 k_G \;\le\; 84.24 L_H + 36.7 \;\le\; 85 L_H.$$

5. **Inner graph $H$.** Identify $\Lambda = [8]^{k_G} \cong \mathbb{F}_2^{3k_G}$, so $\Lambda^s \cong \mathbb{F}_2^M$ where
   $$M \;\coloneqq\; s \log_2 D \;\le\; 85 s L_H \;\le\; 85(\log_2 K + 1)(1.002\sqrt{K}) \;\le\; 86\sqrt{K}(\log_2 K + 1).$$
   For $K = 2^{24}$, $86\sqrt{K}(\log_2 K + 1) = 86 \cdot 4096 \cdot 25 = 8{,}806{,}400 < 16{,}777{,}216 = 2^{24} = K$; because $\frac{\log_2 K + 1}{\sqrt{K}}$ is strictly decreasing on $[2^{24}, \infty)$, we have $M < K$ and therefore
   $$\log_2 M \;<\; \log_2 K \qquad \text{for all } K \ge 2^{24}.$$
   Set $q_H \coloneqq \lceil L_H + \log_2 M \rceil$ and construct $H = \mathrm{Cay}(\mathbb{F}_2^M, C)$ via Lemma 12. Then $c = |C| = 2^{2q_H} < 4 M^2 2^{2L_H}$ and $\lambda(H) \le (M - 1)/2^{q_H} < M / 2^{q_H} \le 2^{-L_H} = \omega_H$.

6. **Final walk family $W$.** Construct the $w$-guided wide-replacement walk multiset $\mathcal{W}(G, H, w) \subseteq S_2^\ell$ of Proposition 2, and map each cloud tuple $(g_\ell, \dots, g_1) \in S_2^\ell$ to the concatenated string in $S^t$ of length $t = t_0 \ell$ (concatenating the length-$t_0$ strings of $g_\ell, \dots, g_1$ in order). Output the resulting multiset $W \subseteq S^t$.

### 5.4 Verification of All Four Guarantees in Regime 2

**1. Operator bias.** Applying Proposition 2 and Theorem 8 to the induced map $g \mapsto f(g) \in \mathcal{L}(\mathcal{H})$ on $V(G) \leftrightarrow S_2$ (which satisfies $\|f(g)\|_{\mathrm{op}} \le 1$, $\|\mathbb{E}[f(g)]\|_{\mathrm{op}} \le \varepsilon$, $\lambda(H) \le \omega_H < \frac{1}{2}$, and $2\omega_G + \varepsilon \le \omega_H^5$):
$$\left\|\mathbb{E}_{u \sim W}[f(u)]\right\|_{\mathrm{op}} \;\le\; \|\widehat{w}\|_{\mathrm{op}} \;\le\; 4\,(2\omega_H)^{\ell - 2} \;=\; 4 \cdot \frac{\lambda}{4} \;=\; \lambda.$$

**2. Walk length.** Using $t_b \le 10 L_H + 7$, $L_H = 1 + \frac{K+2}{\ell - 2}$, $\ell < 2\sqrt{K} + 2$, and $\ell \ge 4096$:
$$t_b\,\ell \;\le\; 17\ell + 10(K+2) + \frac{20(K+2)}{\ell - 2} \;\le\; 11 K \qquad (\text{for all } K \ge 2^{24}).$$
Hence $t = t_a \cdot t_b \ell \le 11\,t_a(\lambda_0)\,\log_2(1/\lambda) = O_{\lambda_0}(\log(1/\lambda))$.

**3. Size bound.** We have $|W| = n' \cdot 2^M \cdot c^\ell$. Taking $\log_2(|W| / N_a)$ term by term:
- **Outer vertex count $n'$:** $n' \le 2 N_1 \le 1250 N_a \cdot 2^{51(10L_H + 6)}$, so
  $$\log_2(n'/N_a) \;\le\; \log_2(1250) + 306 + 510 L_H \;\le\; 317 + 512\sqrt{K}.$$
- **Inner vertex count $2^M$:** since $\log_2 K \ge 24$, $\log_2 K + 1 \le \frac{25}{24}\log_2 K$, so
  $$\log_2(2^M) \;=\; M \;\le\; 86\sqrt{K}(\log_2 K + 1) \;\le\; 90\sqrt{K}\log_2 K.$$
- **Walk branching $c^\ell$:** since $c < 4 M^2 2^{2L_H}$ and $\log_2 M < \log_2 K$,
  $$\log_2(c^\ell) \;<\; 2\ell L_H + 2\ell + 2\ell\log_2 M \;<\; 2(K+2) + \frac{4(K+2)}{\ell - 2} + 4\ell + 2\ell\log_2 K.$$
  Using $\ell - 2 \ge \frac{999}{1000}\sqrt{K}$, $\ell < 2\sqrt{K} + 2$, and $\sqrt{K} \ge 4096$:
  $$\frac{4(K+2)}{\ell - 2} + 4\ell + 4 \;\le\; 13\sqrt{K} + 13, \qquad 2\ell\log_2 K \;\le\; 4.01\sqrt{K}\log_2 K.$$

Summing all three contributions (and noting $330 \le \sqrt{K}\log_2 K$ and $525\sqrt{K} \le \frac{525}{24}\sqrt{K}\log_2 K < 22\sqrt{K}\log_2 K$ for $K \ge 2^{24}$):
$$\log_2\!\left(\frac{|W|}{N_a}\right) \;\le\; 2K + 330 + 525\sqrt{K} + 94.01\sqrt{K}\log_2 K \;\le\; 2K + 118\sqrt{K}\log_2 K \;<\; 2K + 122\sqrt{K}\log_2 K.$$
Since $N_a \le C_a(\lambda_0)|S|$, and for all $K \ge 2^{24}$ we have $\frac{\log_2 K}{\sqrt{K}} < \sqrt{\frac{K+2}{K}}\,\frac{\log_2(K+2)}{\sqrt{K+2}} < 1.001\,\frac{\log_2(K+2)}{\sqrt{K+2}}$, it follows that $118\,\frac{\log_2 K}{\sqrt{K}} < 122\,\frac{\log_2(K+2)}{\sqrt{K+2}} = 122\,\frac{\log_2\log_2(4/\lambda)}{\sqrt{\log_2(4/\lambda)}}$ and therefore
$$|W| \;\le\; C_a(\lambda_0)\,\frac{|S|}{\lambda^{2 + \alpha(\lambda)}}, \qquad \alpha(\lambda) \;\le\; 122\,\frac{\log_2\log_2(4/\lambda)}{\sqrt{\log_2(4/\lambda)}} \;<\; 1 \quad (\text{for all } K \ge 2^{24}).$$
*(Indeed, $\frac{122 \cdot \log_2(2^{24}+2)}{\sqrt{2^{24}+2}} < 0.715 < 1$ for all $K \ge 2^{24}$.)*

**4. Deterministic polynomial runtime.**
- Computing parameters and $w_{2r-1}$ takes $O(\mathrm{poly}(\log(|S|/\lambda)))$ time.
- Building $S^{(a)}, S_1, S_2$ takes $O(n'\,t_0\,\log n') = O_{\lambda_0}(|S|\,\lambda^{-o(1)}\,\mathrm{poly}(\log(|S|/\lambda)))$ time.
- Constructing $\mathbb{F}_{2^{q_H}}$ and $C$ (Lemma 12) takes $O(c\,M\,\mathrm{poly}(q_H)) = O(\lambda^{-o(1)}\,\mathrm{poly}(\log(1/\lambda)))$ time (since $2q_H \le 2L_H + 2\log_2 K + 2 = O(\sqrt{K})$).
- Enumerating all $|W|$ walks and evaluating $\ell$ steps of $\mathrm{Rot}_{k_G}$ and $\mathbb{F}_2^M$-addition per walk takes $O(|W|\,\ell\,(M + k_G \log m + t_0)) = O_{\lambda_0}(|S|\,\lambda^{-(2+\alpha(\lambda))}\,\mathrm{poly}(\log(|S|/\lambda)))$ time. Because $\alpha(\lambda) < 1$ throughout Regime 2, this is bounded by $O_{\lambda_0}(|S|\,\lambda^{-3}\,\mathrm{poly}(\log(|S|/\lambda))) = \mathrm{poly}_{\lambda_0}(|S|, 1/\lambda)$.

This completes the proof of Theorem 1. $\blacksquare$

---

## 6. Independent Verification Summary

The accompanying verification suite `verify_all.py` independently checks:
1. **Combinatorial DCF property:** exhaustive verification of double-conflict-freeness on all $\binom{\ell(r)+1}{2}$ contiguous intervals of $w_{2r-1}$ for $r = 1, \dots, 7$ (up to length $190$).
2. **Exact rational verification of the Theorem 8 inductive constants:** exact `fractions.Fraction` check that $\frac{\omega_H^2 + L\omega_H + (L-1)}{4 \cdot 2^{L-2}} + \frac{1}{4}\sum_{j=1}^{L-2} \frac{j}{2^j} < 1$ for all $L \in \{3, \dots, 200\}$ and $\omega_H = \frac{1}{2}$.
3. **Explicit expanders:** eigenvalue verification of the 8-regular Margulis–Gabber–Galil graphs $G_m$ ($\lambda(G_m) \le 5\sqrt{2}/8$, symmetry, and involutive local invertibility of $\mathrm{Rot}_1$ and $\mathrm{Rot}_2$) for $m = 1, \dots, 20$, and exact Walsh–Hadamard spectral verification of the AGHP powering Cayley graphs $\mathrm{Cay}(\mathbb{F}_2^M, C)$ against $(M-1)/2^q$.
4. **Matrix-valued operator lemmas and exact telescoping identity on noncommuting, non-Hermitian, non-unitary complex matrices ($d = 2, 3, 4$):**
   - Exact brute-force enumeration of all $|V(G)|\,|\Lambda^s|\,|C|^4$ walks matching the operator inner product of Proposition 2 to $< 10^{-13}$.
   - Direct numerical verification of Lemmas 3, 4, 5, and 6 on both $G = G_3$ (Margulis expander on $\mathbb{Z}_3^2$, $\omega_G > 0$) and Cayley expanders on $\mathbb{Z}_{12}$.
   - Machine-precision verification ($< 10^{-13}$) of the exact telescoping identity and exact $M_{a,b} = P_0 \widehat{u}_2 \Pi_f (P \dot{G}_\sigma \widetilde{H}\Pi_f \dot{G}_{\sigma'} P)\widetilde{H}\widehat{u}_1 P_0$ factorization in Theorem 8 on a nontrivial $\omega_G > 0$ noncommuting non-Hermitian matrix instance ($G = G_3$).
   - Direct spectral-norm verification of Theorem 8 ($\|\widehat{w}\|_{\mathrm{op}} \le 4(2\omega_H)^{|w|-2}$) under its exact hypothesis $2\omega_G + \varepsilon \le \omega_H^5$ on noncommuting non-Hermitian complex matrices for both $w_3 = (1,2,3,1)$ ($s=3$, $d=3$) and $w_5 = (1,2,3,1,4,5,1,2,3,1)$ ($s=5$, length $10$, $d=4$).
   - Direct verification of Lemma 9 (Stage 1 operator expander walks) on noncommuting non-Hermitian matrices over $G_4$.
5. **End-to-end parameter inequalities:** verification of every analytic inequality in Section 5 across $K = \log_2(1/\lambda) \in [2^{24}, 2^{48}]$, confirming $\alpha(\lambda) < 122\,\frac{\log_2 K}{\sqrt{K}} < 1$ and $t_b \ell \le 11 K$.

---

## References

- N. Alon, O. Goldreich, J. Håstad, and R. Peralta, *Simple constructions of almost $k$-wise independent random variables*, Random Structures & Algorithms 3(3):289–304 (1992); Addendum, RSA 4(1):119–120 (1993).
- G. Cohen and I. Cohen, *Wide Replacement Products Meet Gray Codes: Toward Optimal Small-Bias Sets*, ECCC Report TR25-179 (2025); Proceedings of the 41st Computational Complexity Conference (CCC 2026), LIPIcs Vol. 383, pp. 21:1–21:27 (`https://doi.org/10.4230/LIPIcs.CCC.2026.21`).
- S. Hoory, N. Linial, and A. Wigderson, *Expander graphs and their applications*, Bulletin of the American Mathematical Society 43(4):439–561 (2006) (`https://www.math.ias.edu/~avi/PUBLICATIONS/MYPAPERS/HLW06/HLW06.pdf`).
- F. G. Jeronimo, T. Mittal, S. Roy, and A. Wigderson, *Almost Ramanujan Expanders from Arbitrary Expanders via Operator Amplification*, FOCS 2022 / SIAM J. Comput. 54(5) (2025) (`https://arxiv.org/abs/2209.07024`).
- A. Ta-Shma, *Explicit, almost optimal, $\varepsilon$-balanced codes*, STOC 2017, pp. 238–251.
