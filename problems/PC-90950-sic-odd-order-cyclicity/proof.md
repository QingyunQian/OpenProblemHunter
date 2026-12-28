# Wang’s bounds for two-prime-power cyclicity and alternative Weyl contraction identities (PC-90950)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Section 5 derives Wang's Case 3a estimate on the active subsystem, so one can see directly why the restrictions $e\ge3$ and $\omega(M)\ge2$ in the broader theorem are unnecessary for this particular step.

The fixed-Weyl twirl and Case 3a inequality are due to [X. Wang, R239 and R240, pinned supplements](https://github.com/vexpaer/justsomepaper/tree/1563cc27a198d0d1374f8896bda58231c3d121a4/papers/wh29-order15-fusion-frames). The review pointed out their direct implication for Theorem C. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9161#issuecomment-8106318381).

## 1. Problem Statement, Conventions, and Main Results

Let $d \ge 4$ be an integer, and let $\omega_d = e^{2\pi i / d}$, $\tau_d = -e^{i\pi / d}$. The cyclic Weyl–Heisenberg (WH) shift and clock operators on $\mathbb{C}^d$ act on the computational basis $\{|x\rangle : x \in \mathbb{Z}/d\mathbb{Z}\}$ by
$$X_d |x\rangle = |x+1\rangle, \qquad Z_d |x\rangle = \omega_d^x |x\rangle, \qquad D_{(p_1, p_2)} = \tau_d^{p_1 p_2} X_d^{p_1} Z_d^{p_2}$$
for $v = (p_1, p_2) \in (\mathbb{Z}/d\mathbb{Z})^2$ (with $p_1, p_2$ lifted to $\mathbb{Z}/2d\mathbb{Z}$ for even $d$, affecting $D_v$ at most by $\pm 1$; throughout we work modulo scalar phases when indexing projective displacements). The operators $\{D_v : v \in (\mathbb{Z}/d\mathbb{Z})^2\}$ form a Hilbert–Schmidt orthogonal basis of $\operatorname{End}(\mathbb{C}^d)$ satisfying
$$\operatorname{Tr}(D_u D_v^\dagger) = d\,\delta_{u,v}, \qquad D_u D_v D_u^\dagger D_v^\dagger = \omega_d^{\langle u, v \rangle} I_d,$$
where $\langle (u_1, u_2), (v_1, v_2) \rangle = u_2 v_1 - u_1 v_2 \pmod d$ is the standard unimodular symplectic pairing on $(\mathbb{Z}/d\mathbb{Z})^2$.

A unit vector $\psi \in \mathbb{C}^d$ is a **rank-one cyclic WH-SIC fiducial** if
$$\bigl|\langle \psi, D_v \psi \rangle\bigr|^2 = \frac{1}{d+1} \qquad \text{for every } v \in (\mathbb{Z}/d\mathbb{Z})^2 \setminus \{0\}. \tag{1}$$
Its projective unitary Clifford stabilizer $S_\psi \le \mathrm{PC}(d) = N_{\mathrm{U}(d)}(\mathrm{WH}(d)) / \mathrm{U}(1)$ consists of all unitary normalizers of the projective displacement group fixing the ray $\mathbb{C}\psi$.

**Problem PC-90950** asks whether every odd-order subgroup $H\le S_\psi$ is cyclic for every $d\ge4$. Wang's work [5], including the large-three-primary supplement, supplies estimates sufficient to deduce cyclicity for all dimensions supported on two primes. The deduction is detailed in Section 5.

Sections 3–4 include an alternative derivation through the Weyl contraction in Theorem A. Theorem B records the resulting trace identities. Neither the exclusion they yield nor the two-prime-power conclusion is claimed as a new obstruction. Theorems D and E concern the structure of other possible subgroups.

---

### Statements of the Main Theorems

> **Theorem A (Cross-Factor Weyl-Contracted Norm Identity).**
> Let $d = AM$ with $\gcd(A, M) = 1$ ($A, M \ge 1$), and identify $\mathbb{C}^d \cong \mathbb{C}^A \otimes \mathbb{C}^M$ via the Chinese Remainder Theorem (CRT). For any WH-SIC fiducial $\psi \in \mathbb{C}^d$ and any $u \in (\mathbb{Z}/A\mathbb{Z})^2$, define the contracted operator $\sigma_M(u) := \operatorname{Tr}_A\bigl((D_u \otimes I_M)|\psi\rangle\langle\psi|\bigr) \in \operatorname{End}(\mathbb{C}^M)$ (so $\sigma_M(0) = \rho_M := \operatorname{Tr}_A(|\psi\rangle\langle\psi|)$). Then
> $$\operatorname{Tr}(\rho_M^2) = \frac{A+M}{AM+1}, \qquad \operatorname{Tr}\bigl(\sigma_M(u)^\dagger \sigma_M(u)\bigr) = \frac{M}{AM+1} \quad \text{for all } u \in (\mathbb{Z}/A\mathbb{Z})^2 \setminus \{0\}.$$

> **Theorem B (Alternative contraction derivation of the mixed $3$-primary bound).**
> Let $d = AM$ with $A = 3^e$ ($e \ge 2$), $t = 3^{e-1}$, $3 \nmid M$, and arbitrary $M \ge 2$ (arbitrarily many prime factors $\omega(M) \ge 1$). Suppose $S_\psi$ contains an order-$3$ element $g = (P_A, U_M) \in \mathrm{SL}(2, \mathbb{Z}/A\mathbb{Z}) \times \mathrm{SL}(2, \mathbb{Z}/M\mathbb{Z})$ where $P_A = I + t M_0 \in \Gamma(t)$ has $\operatorname{rank}_{\mathbb{F}_3}(M_0) = 1$, $\operatorname{Tr}(M_0) = 0 \pmod 3$, and $U_M \neq I_M$. After centering and conjugating $P_A$ to $\bigl(\begin{smallmatrix} 1 & 0 \\ \pm t & 1 \end{smallmatrix}\bigr)$, the decomposition $\psi = \psi_0 + \psi_1 + \psi_2$ along the three eigenspaces $V_r = E_{\omega_3^r}(Z_A^t)$ ($r = 0, 1, 2$) yields positive semidefinite operators $\rho_{M,r} := \operatorname{Tr}_A(|\psi_r\rangle\langle\psi_r|) \succeq 0$ obeying the exact identities
> $$\operatorname{Tr}(\rho_{M,1}\rho_{M,2}) = \frac{A}{3(AM+1)}, \qquad \operatorname{Tr}(\rho_{M,0}^2) + \operatorname{Tr}\bigl((\rho_{M,1} - \rho_{M,2})^2\bigr) = \frac{3M - A}{3(AM+1)}.$$
> In particular, since $\rho_{M,0} \neq 0$, every such stabilizer element requires **$3^e < 3M$ (equivalently $3^{e-1} < M$)** unconditionally.
> - **Corollary B.1 (Sharpened bound for $M_{\mathrm{act}} = M \ge 4$):** $AM + 3 \le (A+3M)\max(\dim B_0, \dim B_1)$, yielding $3^e \le \frac{3}{2}(M+3)$ whenever $U_M$ acts nontrivially on every prime-power factor of $M \ge 4$.
> - **Corollary B.2 (Exact qubit identity, $M = 2$):** For $d = 2\cdot 3^e$, comparing the exact overlaps of $Z_A^t \otimes I_2$ and $Z_A^t \otimes X_2$ gives $\frac{2}{2A+1} = 2p_0(1-p_0) = \frac{A-1}{2A+1}$, forcing $A = 3$, directly contradicting $e \ge 2$.

> **Theorem C (Two-prime-power cyclicity from Wang’s estimates).**
> Let $d = p_1^{e_1} p_2^{e_2} \ge 4$ be any integer with exactly two distinct prime factors ($p_1 < p_2$ prime, $e_1, e_2 \ge 1$). For every rank-one cyclic WH-SIC fiducial $\psi \in \mathbb{C}^d$, every odd-order subgroup $H \le S_\psi$ is cyclic. There are **no** exceptions.

> **Theorem D (General Odd-Prime Principal Fiber-Collision Bound).**
> Let $p$ be an odd prime, $L = p^e$ ($e \ge 2$), $p \nmid D$ ($D \ge 2$), $d = LD$, and $T = p^{e-1}(\mathbb{Z}/L\mathbb{Z})^2 \cong \mathbb{F}_p^2$. Write $\rho_{D,\chi} := \operatorname{Tr}_L(|\psi_\chi\rangle\langle\psi_\chi|)$ for the components of $\psi$ across the $p^2$ joint eigenspaces of $\{D_u : u \in T\}$. Then
> $$\sum_{\chi \in \widehat{T}} \operatorname{Tr}(\rho_{D,\chi}^2) = \frac{L + p^2 D}{p^2(LD+1)}.$$
> If a purely principal subgroup $E \cong C_p^r \le \Gamma(p^{e-1})$ acts faithfully on $L$ via a quadratic phase map $\Psi : \widehat{T} \to \mathbb{F}_p^r$ whose fibers $F_y = \Psi^{-1}(y)$ have maximum cardinality $k_{\max} = \max_y |F_y|$, then
> $$(p^2 - k_{\max}) L \le (k_{\max} - 1) p^2 D.$$
> In particular, injective $\Psi$ ($k_{\max}=1$) is unconditionally impossible; $k_{\max}=2$ forces $L \le \frac{p^2}{p^2-2} D$; and split/external rank-2 pencils ($k_{\max}=4$) force $L \le \frac{3p^2}{p^2-4} D$.

> **Theorem E (Reduction for cyclic projections, twirl identity and noncoprime example).**
> 1. Any elementary abelian $E \cong C_q \times C_q \le S_\psi$ ($q$ odd prime) whose projection to every prime-power factor of $d$ is cyclic groups the active factors by kernel into $\mathbb{C}^d \cong \mathbb{C}^{M_0} \otimes \mathbb{C}^{M_1} \otimes \cdots \otimes \mathbb{C}^{M_r}$ with $3 \le r \le q+1$ ($r=2$ is impossible), where $E$ acts trivially on $M_0$ and via pairwise linearly independent homomorphisms $\alpha_j : E \twoheadrightarrow C_q$ on $M_1, \dots, M_r$.
> 2. The exact $2$-design identity $\frac{1}{d^2}\sum_v (D_v \Pi D_v^\dagger)^{\otimes 2} = \frac{I + \mathbb{S}}{d(d+1)}$ holds for **every** Hermitian operator $\Pi = \frac{1}{d}\sum_v c_v D_v$ with $c_0 = 1$ and $|c_v|^2 = \frac{1}{d+1}$ ($v \neq 0$), independently of positivity or idempotency.
> 3. On the non-cyclic three-qubit WH space $\mathbb{C}^2 \otimes \mathbb{C}^2 \otimes \mathbb{C}^2$ with $\mathrm{WH}(2)^{\otimes 3}$, the exact closed-form Hoggar-SIC fiducial
>    $$\psi_{\mathrm{Hoggar}} = \frac{1}{\sqrt{12}}\bigl(2,\, 1+i,\, 1+i,\, 0,\, 1+i,\, 0,\, 0,\, -1+i\bigr)^\top$$
>    satisfies $|\langle \psi_{\mathrm{Hoggar}}, (P_1 \otimes P_2 \otimes P_3)\psi_{\mathrm{Hoggar}} \rangle|^2 = \frac{1}{9}$ for all $63$ non-identity Pauli tensor products and is stabilized identically by the exact local diagonal group
>    $$E = \bigl\langle U_2 \otimes U_2^\dagger \otimes I_2,\; I_2 \otimes U_2 \otimes U_2^\dagger \bigr\rangle \cong C_3 \times C_3 \le \mathrm{SL}(2, \mathbb{F}_2)^3, \qquad U_2 = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 & 1 \\ i & -i \end{pmatrix}.$$
>    This gives an exact solution to the relaxed tensor problem with factors $(2,2,2)$. These are not coprime and do not define a cyclic Chinese-remainder decomposition.

---

## 2. Self-Contained Foundations

We recall the needed foundation results and their proofs, crediting Appleby [1], Zhu [2], Zhu–Teo–Englert [3] and Wang [5, R233/R239/R240].

### Lemma 2.1 (Faithful Symplectic Embedding, CRT Factorization, and Vanishing on Identity Factors)
1. Projective Clifford conjugation induces a homomorphism $\Phi : \mathrm{PC}(d) \to \mathrm{SL}(2, \mathbb{Z}/d\mathbb{Z})$ whose kernel is the projective displacement group $(\mathbb{Z}/d\mathbb{Z})^2$. Its restriction to $S_\psi$ is **injective**.
2. For any coprime factorization $d = AM$ ($\gcd(A, M) = 1$), the cyclic WH representation identifies unitarily with the tensor product $\mathbb{C}^A \otimes \mathbb{C}^M$ (after rescaling a local coordinate by $M^{-1} \bmod A$ and $A^{-1} \bmod M$), and $\mathrm{SL}(2, \mathbb{Z}/d\mathbb{Z}) \cong \mathrm{SL}(2, \mathbb{Z}/A\mathbb{Z}) \times \mathrm{SL}(2, \mathbb{Z}/M\mathbb{Z})$.
3. If $g \in S_\psi$ has symplectic action $(g_A, I_M)$ (acting trivially on $M$), then its projective Clifford lift has the pure-local tensor form $V_A \otimes I_M$ (up to scalar phase), with no complementary displacement on $M$.

*Proof.*
(1) A Clifford unitary $U$ normalizes the projective displacement operators $\{D_v\}$, inducing an automorphism of $(\mathbb{Z}/d\mathbb{Z})^2$ preserving the unimodular commutator pairing $\langle u, v \rangle$, hence an element $F \in \mathrm{SL}(2, \mathbb{Z}/d\mathbb{Z})$. If $F = I$, then $U D_v U^\dagger = \chi(v) D_v$ for a character $\chi$ of $(\mathbb{Z}/d\mathbb{Z})^2$; nondegeneracy of $\langle \cdot, \cdot \rangle$ yields a unique $t \in (\mathbb{Z}/d\mathbb{Z})^2$ with $\chi(v) = \omega_d^{\langle t, v \rangle}$, so $D_t^\dagger U$ commutes with the operator basis $\{D_v\}$ and is scalar. If $D_t \in S_\psi$ with $t \neq 0$, then $|\langle \psi, D_t \psi \rangle|^2 = 1$, contradicting (1) since $\frac{1}{d+1} < 1$. Thus $\Phi|_{S_\psi}$ is injective.

(2) Write $x \in \mathbb{Z}/AM\mathbb{Z}$ via CRT as $(x_A, x_M) \in \mathbb{Z}/A\mathbb{Z} \times \mathbb{Z}/M\mathbb{Z}$ with $x \equiv M M^* x_A + A A^* x_M \pmod{AM}$, where $M M^* \equiv 1 \pmod A$ and $A A^* \equiv 1 \pmod M$. Then $X_d$ corresponds to $X_A \otimes X_M$ and $Z_d$ corresponds to $Z_A^{M^*} \otimes Z_M^{A^*}$; rescaling the local $Z$-coordinates by the units $M$ and $A$ recovers the exact product of standard local WH groups on $\mathbb{C}^A \otimes \mathbb{C}^M$.

(3) Choosing local implementing Clifford unitaries $V_A$ for $g_A$ and $I_M$ for $I_M$ (which exist by uniqueness of the irreducible WH representation, or explicitly via Appleby [2005]), the kernel characterization of (1) shows that any projective lift of $(g_A, I_M)$ has the form $V_A \otimes D_t$ for some $t \in (\mathbb{Z}/M\mathbb{Z})^2$ (absorbing any $A$-displacement into $V_A$). For every $w \in (\mathbb{Z}/M\mathbb{Z})^2$, conjugating $I_A \otimes D_w$ by $V_A \otimes D_t$ multiplies it by $\omega_M^{\langle t, w \rangle}$. Since $V_A \otimes D_t$ stabilizes $\mathbb{C}\psi$,
$$\langle \psi | (I_A \otimes D_w) | \psi \rangle = \omega_M^{\langle t, w \rangle} \langle \psi | (I_A \otimes D_w) | \psi \rangle.$$
By (1), $\langle \psi | (I_A \otimes D_w) | \psi \rangle \neq 0$ for every $w$, forcing $\omega_M^{\langle t, w \rangle} = 1$ for all $w \in (\mathbb{Z}/M\mathbb{Z})^2$. Nondegeneracy of the symplectic pairing yields $t = 0$. $\square$

---

### Lemma 2.2 (Local Centering on Odd Factors, Fixed-Weyl Twirling, and Subgroup Fourier Parseval)
1. **Centering on odd factors:** Let $d = AM$ ($\gcd(A, M) = 1$) with $A$ **odd**, and let $V_A \otimes V_M$ stabilize $\mathbb{C}\psi$ with symplectic part $(g_A, g_M)$. Then there exists a local displacement $D_w \otimes I_M$ such that conjugating $\psi$ by $D_w \otimes I_M$ preserves fiduciality, leaves $V_M$ unchanged, and replaces $V_A$ (up to scalar phase) by the exact centered covariant lift $U_{g_A}$ satisfying $U_{g_A} D_v U_{g_A}^\dagger = D_{g_A v}$ for all $v \in (\mathbb{Z}/A\mathbb{Z})^2$.
2. **Fixed-Weyl-subgroup twirling (Wang [2026, R239]):** Let $d = AC$ ($\gcd(A, C) = 1$, allowing $C = 1$) and suppose $V_A \otimes I_C$ stabilizes $\mathbb{C}\psi$. Let $K \le (\mathbb{Z}/A\mathbb{Z})^2$ be any subgroup fixed pointwise by the symplectic action of $V_A$ (no isotropy needed), and set $\mathcal{E}_K(\rho_A) := |K|^{-1} \sum_{k \in K} D_k \rho_A D_k^\dagger$. Then $\mathcal{E}_K(\rho_A)$ is supported in the same occupied eigenspace of $V_A$ (of dimension $m$) and satisfies
   $$\operatorname{Tr}\bigl(\mathcal{E}_K(\rho_A)^2\bigr) = \frac{A/|K| + C}{d+1}, \qquad m(A + C|K|) \ge |K|(d+1). \tag{2}$$
   Taking $K = \{0\}$ yields the exact bipartite purity identity $\operatorname{Tr}(\rho_A^2) = \frac{A+C}{AC+1}$ (Zhu–Teo–Englert [2010]) and $\operatorname{rank}(\rho_A) \ge \frac{AC+1}{A+C}$ (in particular $\operatorname{rank}(\rho_A) > A/2$ whenever $A \le C$).
3. **Abelian subgroup Fourier Parseval:** If $T \le (\mathbb{Z}/A\mathbb{Z})^2$ is isotropic (so $\{D_u : u \in T\}$ commute up to scalars and generate a genuine projective-trivial abelian representation of $T$ when $A$ is odd) with spectral projectors $\{\Pi_\chi : \chi \in \widehat{T}\}$ and probabilities $w_\chi = \langle \psi | (\Pi_\chi \otimes I_C) | \psi \rangle$, then
   $$|T| \sum_{\chi \in \widehat{T}} w_\chi^2 = 1 + \frac{|T| - 1}{d+1}. \tag{3}$$
   If at most $k$ characters satisfy $w_\chi > 0$, Cauchy–Schwarz forces $|T|/k \le 1 + (|T|-1)/(d+1)$.

*Proof.*
(1) When $A$ is odd, $\tau_A = \omega_A^{(A+1)/2}$, so the symmetric Weyl operators $D_v = \omega_A^{2^{-1} v_1 v_2} X_A^{v_1} Z_A^{v_2}$ satisfy $D_u D_v = \omega_A^{2^{-1}\langle u, v \rangle} D_{u+v}$ and $D_v^\dagger = D_{-v}$. Hence $D_v \mapsto D_{g_A v}$ is a $*$-algebra automorphism of $\operatorname{End}(\mathbb{C}^A)$, implemented by a unique (up to phase) unitary $U_{g_A}$. By Lemma 2.1(1), $V_A = \text{scalar} \cdot D_s U_{g_A}$ for some $s \in (\mathbb{Z}/A\mathbb{Z})^2$. For every $v \in K_A = \ker(g_A - I)$, conjugating $D_v \otimes I_M$ by $V_A \otimes V_M$ yields $\omega_A^{\langle s, v \rangle} D_v \otimes I_M$. Because $\langle \psi | (D_v \otimes I_M) | \psi \rangle \neq 0$, we must have $\langle s, v \rangle \equiv 0 \pmod A$ for all $v \in K_A$. Since $\langle (g_A - I)w, v \rangle = \langle w, (g_A^{-1} - I)v \rangle$ and $|K_A^\perp| = A^2/|K_A| = |\operatorname{im}(g_A - I)|$, we have $K_A^\perp = \operatorname{im}(g_A - I)$. Writing $s = (g_A - I)w$ and conjugating by $D_w \otimes I_M$ eliminates $s$.

(2) For each $k \in K$, $(V_A \otimes I_C)(D_k \otimes I_C)(V_A^\dagger \otimes I_C) = \phi(k) (D_k \otimes I_C)$ with $|\phi(k)| = 1$; nonvanishing of $\langle \psi | (D_k \otimes I_C) | \psi \rangle$ forces $\phi(k) = 1$, so $V_A$ commutes with every $D_k$ ($k \in K$). Thus each $D_k \rho_A D_k^\dagger$ — and hence $\mathcal{E}_K(\rho_A)$ — remains supported on the occupied eigenspace of $V_A$ of dimension $m$, with trace $1$. Conjugating the Weyl expansion $\rho_A = A^{-1} \sum_v c_{(v,0)} D_v$ by $D_k$ multiplies $D_v$ by $\omega_A^{\langle k, v \rangle}$; averaging over $k \in K$ annihilates precisely $v \notin K^\perp$, leaving $\mathcal{E}_K(\rho_A) = A^{-1} \sum_{v \in K^\perp} c_{(v,0)} D_v$. Since $|K^\perp| = A^2/|K|$, Weyl orthogonality and (1) give
$$\operatorname{Tr}\bigl(\mathcal{E}_K(\rho_A)^2\bigr) = \frac{1}{A}\left(1 + \frac{|K^\perp| - 1}{d+1}\right) = \frac{A/|K| + C}{d+1}.$$
Since $\operatorname{Tr}(\mathcal{E}_K(\rho_A)) = 1$ and $\operatorname{rank}(\mathcal{E}_K(\rho_A)) \le m$, Cauchy–Schwarz gives $\operatorname{Tr}(\mathcal{E}_K(\rho_A)^2) \ge 1/m$, yielding (2).

(3) Write $\Pi_\chi = |T|^{-1} \sum_{u \in T} \overline{\chi(u)} D_u$. By discrete Fourier Parseval on $T$, $|T|\sum_\chi w_\chi^2 = \sum_{u \in T} |\langle \psi | (D_u \otimes I_C) | \psi \rangle|^2 = 1 + (|T|-1)/(d+1)$. $\square$

---

### Lemma 2.3 (Odd Prime-Order Symplectic Elements on a Prime-Power Factor $a = p^e$)
Let $d = ab$ ($\gcd(a, b) = 1$, allowing $b = 1$) with $a = p^e$ ($p$ prime, $e \ge 1$), and let $g \in \mathrm{SL}(2, \mathbb{Z}/a\mathbb{Z})$ have odd prime order $q$, implemented on a stabilizing Clifford factor by $V$ normalized to $V^q = I_a$.
1. **(Semisimple case, $q \neq p$):** Every nonidentity power $g^j$ ($1 \le j < q$) satisfies $\ker(g^j - I) = \{0\}$ and $|\operatorname{Tr}(V^j)| = 1$. Writing $a = hq \pm 1$ (necessarily $q \mid (p^2-1)$), the eigenvalue multiplicities of $V$ form the unique balanced $q$-tuple summing to $a$: $(h+1, h, \dots, h)$ if $a \equiv 1 \pmod q$, and $(h, \dots, h, h-1)$ if $a \equiv -1 \pmod q$, with maximum multiplicity $m(a, q) \le (a+q-1)/q$. If $V \otimes I_b$ stabilizes $\psi$ and $a \le b$, this is **impossible**.
2. **(Prime unipotent case, $a = p$ odd, $q = p$):** No pure-local stabilizer $V \otimes I_b$ of order $p$ exists unless $d = p = 3$ (excluded by $d \ge 4$).
3. **(Top congruence layer, $a = p^e$, $p$ odd, $e \ge 2$, $q = p$, $g \equiv I \pmod p$):** Every such order-$p$ element satisfies $g = I + p^{e-1} M_0$ with $M_0 \in \mathfrak{sl}_2(\mathbb{F}_p) \setminus \{0\}$, and no pure-local stabilizer $V \otimes I_b$ of this type exists for **any** $b \ge 1$.
4. **(Order lifting, $a = p^e$, $p$ odd, $e \ge 2$, $q = p$, $g \not\equiv I \pmod p$):** No such order-$p$ element exists for $p \ge 5$. For $p = 3$, necessarily $\operatorname{Tr}(g) \equiv -1 \pmod{3^e}$, $|\ker(g - I)| = 3$, $|\operatorname{Tr}(V^j)|^2 = 3$ ($j = 1, 2$), and the centered multiplicities of $V$ are a permutation of $(t+1, t, t-1)$ where $t = 3^{e-1}$.

*Proof.*
(1) The kernel of $\mathrm{SL}(2, \mathbb{Z}/p^e\mathbb{Z}) \to \mathrm{SL}(2, \mathbb{F}_p)$ is a $p$-group (successive layers $I + p^k M \bmod p^{k+1}$ are elementary abelian $p$-groups). Thus $g \bmod p$ has order $q \neq p$, is semisimple of determinant $1$, and cannot have eigenvalue $1$ (else both eigenvalues would be $1$, giving $p$-power order). Hence $g^j - I$ is invertible over $\mathbb{Z}/a\mathbb{Z}$ for $1 \le j < q$. Conjugation by $V^j$ permutes the orthogonal Weyl basis $\{D_v\}$ up to phases, fixing only $v = 0$, so $|\operatorname{Tr}(V^j)|^2 = \operatorname{Tr}(\operatorname{Ad}(V^j)) = 1$. Writing $n_0, \dots, n_{q-1}$ for the eigenspace multiplicities of $V$, Fourier Parseval gives $\sum n_r = a$ and $\sum n_r^2 = q^{-1}(a^2 + q - 1)$, which uniquely achieves the integer minimum of $\sum n_r^2$ for $\sum n_r = a$, pinning $\{n_r\}$ to the balanced tuple. Its maximum satisfies $m(a, q) \le a/2$ for all $a \ge 4, q \ge 3$, and $m(2, 3) = 1 = 2/2$, $m(3, q) = 1 < 3/2$, contradicting $\operatorname{rank}(\rho_a) > a/2$ when $a \le b$.

(2) In $\mathrm{SL}(2, \mathbb{F}_p)$ ($p$ odd), any order-$p$ element is conjugate to a shear $\bigl(\begin{smallmatrix} 1 & 0 \\ c & 1 \end{smallmatrix}\bigr)$ ($c \in \mathbb{F}_p^\times$). By Lemma 2.2(1), we center $V$ so that $V |x\rangle = \omega_p^{2^{-1} c x^2} |x\rangle$ in the $Z_p$-eigenbasis. Each level set of $x \mapsto c x^2 \pmod p$ has size at most $2$, so at most $2$ eigenvalues of $Z_p$ carry nonzero probability mass in $\psi$. Applying Lemma 2.2(3) to $T = \langle Z_p \rangle$ gives $p/2 \le 1 + (p-1)/(d+1)$. For $p \ge 5$, $d \ge p$ gives $1 + (p-1)/(d+1) < 2 < 5/2 \le p/2$; for $p = 3$, $d \ge 4$ with $3 \mid d$ gives $d \ge 6$, so $1 + 2/(d+1) \le 9/7 < 3/2$, a contradiction.

(3) Write $g = I + p^k M_0$ with $1 \le k \le e-1$ maximal and $M_0 \not\equiv 0 \pmod p$. By the binomial theorem, if $k \le e-2$, then $g^p \equiv I + p^{k+1} M_0 \pmod{p^{k+2}}$ (including $p = 3, k = 1$, since $3 \cdot 3^2 = 27$ and $3^3 = 27$ both vanish mod $3^{k+2}$? Check carefully: for $p = 3, k = 1, e \ge 3$, $(I + 3M_0)^3 = I + 9 M_0 + 27 M_0^2 + 27 M_0^3 \equiv I + 9 M_0 \pmod{27}$ because $M_0$ is traceless mod $3$, and Wait: $9 M_0 \not\equiv 0 \pmod{27}$!! Indeed $\binom{3}{1} 3^k = 3^{k+1}$, $\binom{3}{2} 3^{2k} = 3^{2k+1} \ge 3^{k+2}$ since $k \ge 1$, and $3^{3k} \ge 3^{k+2}$ since $2k \ge 2$! Thus $g^p \equiv I + p^{k+1} M_0 \pmod{p^{k+2}}$ holds for **every** odd prime $p \ge 3$ and every $k \ge 1$!). Hence $g^p = I \pmod{p^e}$ forces $k = e-1$, and $\det(I + p^{e-1} M_0) \equiv 1 + p^{e-1}\operatorname{Tr}(M_0) \equiv 1 \pmod{p^e}$ gives $\operatorname{Tr}(M_0) \equiv 0 \pmod p$.

Now let $T = p^{e-1}(\mathbb{Z}/a\mathbb{Z})^2 \cong \mathbb{F}_p^2$. All pairings on $T$ vanish mod $a$, so $\{D_u : u \in T\}$ form a genuine commuting representation of $\mathbb{F}_p^2$ on $\mathbb{C}^a$. Since $g \equiv I \pmod{p^{e-1}}$, $g(pv) = pv$ for all $v$, so the centered lift $V$ commutes with every $D_{pv}$, hence lies in the commutant $\operatorname{span}\{D_u : u \in T\}$ (Weyl expansion shows only labels in $(p(\mathbb{Z}/a\mathbb{Z})^2)^\perp = T$ commute with all $D_{pv}$). Thus $V$ acts as a scalar phase $\omega_p^{F(\chi)}$ on each character eigenspace $W_\chi$ ($\chi \in \widehat{T} \cong \mathbb{F}_p^2$), for some nonconstant function $F : \mathbb{F}_p^2 \to \mathbb{F}_p$. For any $v \in (\mathbb{Z}/a\mathbb{Z})^2$, $D_v$ translates $\chi \mapsto \chi + h_v$ (surjectively onto $\mathbb{F}_p^2$), and $V D_v V^\dagger = \text{phase} \cdot D_{gv} = \text{phase} \cdot D_v D_{gv-v}$ with $gv - v \in T$ implies that $F(\chi + h) - F(\chi)$ is an affine linear function of $\chi$ for every $h \in \mathbb{F}_p^2$. Commuting coordinate differences force $F$ to be a nonconstant polynomial of total degree $\le 2$ on $\mathbb{F}_p^2$.

If $V \otimes I_b$ stabilizes $\psi$, the probability distribution $\{w_\chi\}$ of $T$ is supported on a single level set $F^{-1}(c)$. Any nonconstant quadratic/linear polynomial over $\mathbb{F}_p$ has at most $2p$ zeros (at most $2$ on each line not contained in the variety, and at most $2$ lines). Lemma 2.2(3) gives
$$\frac{p^2}{2p} = \frac{p}{2} \le 1 + \frac{p^2 - 1}{d+1}.$$
For $p \ge 5$, $d \ge p^2$ gives $1 + (p^2-1)/(p^2+1) < 2 < 5/2 \le p/2$. For $p = 3$ and $d \ge 18$, $1 + 8/(d+1) \le 1 + 8/19 < 3/2$. For the sole remaining boundary $p = 3, d = 9$ ($e = 2, b = 1$), (3) requires $9 \sum_\chi w_\chi^2 = 9/5$, so any level set must have size $\ge 5$:
- Degree $1$ (rank $0$): level size is $3 < 5$.
- Rank-$1$ quadratic with nonzero radical linear term: level size is $3 < 5$; without radical linear term, $F$ depends on one linear coordinate, so the order-$3$ marginal has support size $\le 2$, contradicting $3/2 \le 1 + 2/10 = 6/5$.
- Rank-$2$ anisotropic quadratic: equivalent to the $\mathbb{F}_9/\mathbb{F}_3$ norm up to shift/scale, with level sizes $1$ and $4 < 5$.
- Rank-$2$ split quadratic: equivalent to $xy$ up to affine transformation; its only level set of size $\ge 5$ is the union of the two coordinate axes (size $5$), where equality $9 \sum w_\chi^2 = 9/5$ forces uniform mass $w_\chi = 1/5$ on those $5$ points. Evaluating the Fourier transform at a frequency $(k_1, k_2)$ with $k_1, k_2 \not\equiv 0 \pmod 3$ gives $\bigl|\frac{1}{5}(1 + \omega + \omega^2 + 1 + \omega + \omega^2 - 1)\bigr|^2 = \frac{1}{25} \neq \frac{1}{10}$, contradicting (1).

(4) Set $A = g - I$. Modulo $p$, $g$ is nonidentity unipotent of trace $2$, so Cayley–Hamilton $g^2 - (\operatorname{Tr} g) g + I = 0$ gives $A^2 = (\operatorname{Tr} g - 2) g \equiv 0 \pmod p$. For $p \ge 5$, expanding $(I + A)^p \bmod p^2$ kills $A^p$ (since $p \ge 5 \implies A^4 \equiv 0 \pmod{p^2}$) and all intermediate binomial terms $\binom{p}{j} A^j$ for $j \ge 2$ (since $p \mid \binom{p}{j}$ and $p \mid A^j$), leaving $g^p \equiv I + p A \not\equiv I \pmod{p^2}$, impossible. For $p = 3$, Cayley–Hamilton gives $g^3 - I = (\operatorname{Tr} g + 1)\bigl((\operatorname{Tr} g - 1) g - I\bigr) = 0$. Modulo $3$, $(\operatorname{Tr} g - 1)g - I \equiv g - I \not\equiv 0 \pmod 3$ has a unit entry, forcing $\operatorname{Tr} g \equiv -1 \pmod{3^e}$. Then $\det(g - I) = 2 - \operatorname{Tr} g \equiv 3 \pmod{3^e}$ and $g - I$ has a unit entry, so its Smith normal form over $\mathbb{Z}/3^e\mathbb{Z}$ is $\operatorname{diag}(1, 3)$, yielding $|\ker(g - I)| = 3$. Centering $V$ via Lemma 2.2(1) gives $|\operatorname{Tr}(V^j)|^2 = |\ker(g^j - I)| = 3$ for $j = 1, 2$; Parseval gives $\sum_{r=0}^2 (n_r - t)^2 = \frac{1}{3}(3 + 3) = 2$ with $\sum (n_r - t) = 0$, uniquely pinning $\{n_r\} = \{t+1, t, t-1\}$. $\square$

---

### Lemma 2.4 & Proposition 2.5 (Self-Contained Odd-Order Abelianity and Prime-Power Cyclicity; cf. Wang [2026, R233])
1. **Lemma 2.4:** For every prime $p$ and every odd-order subgroup $G \le \mathrm{SL}(2, \mathbb{F}_p)$, the commutator subgroup $G'$ is a $p$-group. If $p \nmid |G|$, then $G$ is cyclic. For $p \in \{2, 3\}$, every odd-order subgroup of $\mathrm{SL}(2, \mathbb{F}_p)$ is cyclic.
2. **Proposition 2.5:** For every $d \ge 4$ and every cyclic WH-SIC fiducial $\psi \in \mathbb{C}^d$, every odd-order subgroup $H \le S_\psi$ is **abelian**. If $d = p^e$ is a prime power, then $H$ is **cyclic**.

*Proof.*
(Lemma 2.4) For $p = 2, 3$, $|\mathrm{SL}(2, \mathbb{F}_p)| = 6, 24$, whose odd parts are $3$, so all odd-order subgroups have order $1$ or $3$. Assume $p \ge 5$ and $|G| = h > 1$ is odd (so $-I \notin G$, and $G$ acts faithfully on $\mathbb{P}^1(\overline{\mathbb{F}_p})$). Nonidentity semisimple elements fix $2$ points, nonidentity unipotents fix $1$. Each point stabilizer $G_x$ maps to $\overline{\mathbb{F}_p}^\times$ with kernel a $p$-group of translations; hence prime-to-$p$ point stabilizers are cyclic. Count pairs $(x, g)$ with $g \in G \setminus \{1\}$ fixing $x$: each special orbit of stabilizer order $l > 1$ contributes $h - h/l \in [\frac{2}{3}h, h-1]$ (since $l \ge 3$ is odd).
- If $p \nmid h$, the total count is $2(h-1)$. Since $\frac{4}{3}h \le 2(h-1) < 2h$, there are exactly $2$ special orbits, forcing $2(h-1) = (h - h/l_1) + (h - h/l_2) \implies h/l_1 + h/l_2 = 2 \implies l_1 = l_2 = h$. Thus $G$ fixes two points and is cyclic.
- If $p \mid h$, each Sylow $p$-subgroup has order $p$ (since $p \parallel |\mathrm{SL}(2, \mathbb{F}_p)|$) and fixes a unique rational point; conversely every rational point stabilizer has a unique Sylow $p$-subgroup. Thus these points form a single orbit of size $n$ (the Sylow $p$-number, $n \equiv 1 \pmod p$, $n$ odd) with stabilizer order $pk$ ($k \mid (p-1)/2$ odd, $h = npk$). There are $n(p-1)$ nonidentity unipotents, so the remaining special orbits contribute
  $$2(h-1) - n(p-1) - (h - n) = h - 2 - n(p-2) < h.$$
  Since each contributes at least $\frac{2}{3}h$, there is at most one such orbit. If none, $n[p(k-1)+2] = 2$ forces $n = 1$. If one, its length is $L = 2 + n(p-2)$, dividing $h = npk$. Since $n$ is odd and $\gcd(L, n) = \gcd(2, n) = 1$, we have $L \mid pk$. If $n > 1$, then $n \ge p+1$ gives $L \ge 2 + (p+1)(p-2) = p^2 - p > p(p-1)/2 \ge pk$, contradiction. Hence $n = 1$: the unique Sylow $p$-subgroup $P$ is normal in $G$, fixes a unique point preserved by $G$, and $G/P$ embeds in $\mathbb{F}_p^\times$ (cyclic), so $G' \le P$ is a $p$-group.

(Proposition 2.5) Embed $H \hookrightarrow \prod_{i=1}^s \mathrm{SL}(2, \mathbb{Z}/a_i\mathbb{Z})$ ($a_i = p_i^{e_i}$) by Lemma 2.1. For each $i$, the image of the commutator $H'$ modulo $p_i$ is a $p_i$-group by Lemma 2.4 (trivial for $p_i \in \{2, 3\}$); lifting through the $p_i$-group reduction kernel shows that the $a_i$-projection of $H'$ is a $p_i$-group (trivial for $p_i = 2$ by odd order). If $H' \neq \{1\}$, Cauchy's theorem yields an element $g \in H'$ of odd prime order $q$, necessarily supported on the single factor $a_i = q^{e_i}$ (since the $a_j$-projection of $H'$ is a $p_j$-group with $p_j \neq q$ for $j \neq i$). If $e_i = 1$, Lemma 2.3(2) forbids $g$ (and for $q = 3$, the mod-$3$ commutator is already trivial). If $e_i \ge 2$, Lemma 2.3(4) forces $g \equiv I \pmod q$ when $q \ge 5$, while for $q = 3$ the mod-$3$ commutator is already trivial so $g \equiv I \pmod 3$; in both cases Lemma 2.3(3) excludes $g$. Thus $H' = \{1\}$, i.e., $H$ is abelian.

If $d = p^e$ is a prime power, the reduction kernel $\ker(\mathrm{SL}(2, \mathbb{Z}/p^e\mathbb{Z}) \to \mathrm{SL}(2, \mathbb{F}_p))$ intersects $H$ trivially (by odd order for $p = 2$, and by Lemma 2.3(3) for odd $p$). Thus $H$ embeds in $\mathrm{SL}(2, \mathbb{F}_p)$ as an abelian odd-order subgroup; its prime-to-$p$ Sylow subgroups are cyclic by Lemma 2.4, and its Sylow $p$-subgroup has order dividing $p$, so $H$ is cyclic. $\square$

---

## 3. Centralizer Rank-One Dichotomy in $\mathrm{SL}(2, \mathbb{Z}/3^e\mathbb{Z})$

### Lemma 3.1 (Centralizer Rank-One Dichotomy; cf. Wang [2026, R240])
Let $e \ge 2$, $A = 3^e$, $t = 3^{e-1}$, and let $E \cong C_3 \times C_3 \le \mathrm{SL}(2, \mathbb{Z}/A\mathbb{Z})$. Denote reduction modulo $3$ by $\pi_3 : \mathrm{SL}(2, \mathbb{Z}/A\mathbb{Z}) \to \mathrm{SL}(2, \mathbb{F}_3)$. Then either:
1. **(Purely principal)** $\pi_3(E) = \{I\}$, so $E \le \Gamma(t) = \{I + t M_0 : M_0 \in \mathfrak{sl}_2(\mathbb{F}_3)\}$; or
2. **(Mixed)** $|\pi_3(E)| = 3$, so $E = \langle U, P \rangle$ where $U$ is nonprincipal ($\operatorname{Tr} U \equiv -1 \pmod A$) and $P = I + t M_0 \in \Gamma(t) \setminus \{I\}$. In this mixed case, necessarily $\operatorname{rank}_{\mathbb{F}_3}(M_0) = 1$, and conjugating $P$ in $\mathrm{SL}(2, \mathbb{Z}/A\mathbb{Z})$ brings $P$ to the shear $\bigl(\begin{smallmatrix} 1 & 0 \\ c t & 1 \end{smallmatrix}\bigr)$ ($c \in \{\pm 1\}$), whose centered unitary lift $V_P$ (normalized to $V_P^3 = I_A$) acts diagonally in the $Z_A$-eigenbasis $\{|x\rangle : x \in \mathbb{Z}/A\mathbb{Z}\}$ by
   $$V_P |x\rangle = \omega_3^{-c x^2} |x\rangle = \begin{cases} |x\rangle & \text{if } 3 \mid x \quad (x \in V_0 = E_1(Z_A^t),\ \dim = t), \\ \omega_3^{-c} |x\rangle & \text{if } 3 \nmid x \quad (x \in V_1 \oplus V_2 = E_{\omega_3}(Z_A^t) \oplus E_{\omega_3^2}(Z_A^t),\ \dim = 2t), \end{cases}$$
   with third eigenspace $W_2 = \ker(V_P - \omega_3^{c} I_A) = \{0\}$ (exact multiplicities $(2t, t, 0)$).

*Proof.*
Since $|\mathrm{SL}(2, \mathbb{F}_3)| = 24 = 2^3 \cdot 3$, $|\pi_3(E)| \in \{1, 3\}$. If $|\pi_3(E)| = 1$, Lemma 2.3(3) yields $E \le \Gamma(t)$. Otherwise $|\pi_3(E)| = 3$, so $\ker(\pi_3|_E) = \langle P \rangle$ with $P = I + t M_0$ ($M_0 \in \mathfrak{sl}_2(\mathbb{F}_3) \setminus \{0\}$) and $E = \langle U, P \rangle$ with $\bar{U} = \pi_3(U)$ of order $3$. Commutativity $UP \equiv PU \pmod A$ implies $t(UM_0 - M_0 U) \equiv 0 \pmod{3^e}$, i.e., $\bar{U} M_0 = M_0 \bar{U}$ in $M_2(\mathbb{F}_3)$. Since $\bar{U}^3 = I$ and $\bar{U} \neq I$ over $\mathbb{F}_3$, $(\bar{U} - I)^2 = 0$, so $\bar{U}$ is conjugate in $\mathrm{GL}(2, \mathbb{F}_3)$ to $T = \bigl(\begin{smallmatrix} 1 & 1 \\ 0 & 1 \end{smallmatrix}\bigr)$. Any traceless $\widetilde{M} = \bigl(\begin{smallmatrix} \alpha & \beta \\ \gamma & -\alpha \end{smallmatrix}\bigr) \in \mathfrak{sl}_2(\mathbb{F}_3)$ commuting with $T$ satisfies $\gamma = 0$ and $\alpha = -\alpha \pmod 3 \implies \alpha = 0$; since $M_0 \neq 0$, $\beta \in \mathbb{F}_3^\times$, so $\operatorname{rank}_{\mathbb{F}_3}(M_0) = 1$.

Every rank-$1$ traceless matrix in $\mathfrak{sl}_2(\mathbb{F}_3)$ is conjugate in $\mathrm{SL}(2, \mathbb{F}_3)$ to $\bigl(\begin{smallmatrix} 0 & 0 \\ c & 0 \end{smallmatrix}\bigr)$ ($c \in \{\pm 1\}$); since $\mathrm{SL}(2, \mathbb{Z}/A\mathbb{Z}) \to \mathrm{SL}(2, \mathbb{F}_3)$ is surjective (elementary transvections lift directly), $P$ is conjugate in $\mathrm{SL}(2, \mathbb{Z}/A\mathbb{Z})$ to $\bigl(\begin{smallmatrix} 1 & 0 \\ c t & 1 \end{smallmatrix}\bigr)$. Defining $V_P |x\rangle = \omega_A^{-c t x^2} |x\rangle = \omega_3^{-c x^2} |x\rangle$ (noting $2(-ct) \equiv ct \pmod{3t}$), direct calculation verifies
$$V_P Z_A V_P^\dagger = Z_A, \qquad V_P X_A V_P^\dagger |x\rangle = \omega_A^{-ct((x+1)^2 - x^2)} |x+1\rangle = \omega_A^{-ct} \omega_A^{ct x} |x+1\rangle = \omega_A^{2^{-1} c t} X_A Z_A^{ct} |x\rangle = D_{(1, ct)} |x\rangle,$$
so $V_P$ is the exact centered lift of $\bigl(\begin{smallmatrix} 1 & 0 \\ ct & 1 \end{smallmatrix}\bigr)$ with $V_P^3 = I_A$. Since $x^2 \equiv 0 \pmod 3$ for $3 \mid x$ ($t$ values) and $x^2 \equiv 1 \pmod 3$ for $3 \nmid x$ ($2t$ values), the asserted eigenspace decomposition and multiplicities $(2t, t, 0)$ follow immediately. $\square$

---

## 4. Proofs of Theorem A and Theorem B

### Proof of Theorem A (Cross-Factor Weyl-Contracted Norm Identity)
Let $d = AM$ with $\gcd(A, M) = 1$ and $\psi \in \mathbb{C}^A \otimes \mathbb{C}^M$ a WH-SIC fiducial. For any $O \in \operatorname{End}(\mathbb{C}^M)$ (not necessarily Hermitian), expanding $O = M^{-1} \sum_{w \in (\mathbb{Z}/M\mathbb{Z})^2} \operatorname{Tr}(O D_w) D_w^\dagger$ and using $\operatorname{Tr}(D_w D_{w'}^\dagger) = M \delta_{w, w'}$ gives the exact Hilbert–Schmidt Parseval identity
$$\operatorname{Tr}(O^\dagger O) = \frac{1}{M} \sum_{w \in (\mathbb{Z}/M\mathbb{Z})^2} \bigl|\operatorname{Tr}(O D_w)\bigr|^2.$$
Apply this to $O = \sigma_M(u) := \operatorname{Tr}_A\bigl((D_u \otimes I_M)|\psi\rangle\langle\psi|\bigr)$. For every $w \in (\mathbb{Z}/M\mathbb{Z})^2$,
$$\operatorname{Tr}_M\bigl(\sigma_M(u) D_w\bigr) = \operatorname{Tr}_{AM}\bigl((D_u \otimes D_w)|\psi\rangle\langle\psi|\bigr) = \langle \psi | (D_u \otimes D_w) | \psi \rangle.$$
- When $u = 0$, $(0, 0)$ contributes $1$ and the $M^2 - 1$ nonzero $w$ each contribute $\frac{1}{AM+1}$ by (1), yielding $\operatorname{Tr}(\rho_M^2) = \frac{1}{M}\bigl(1 + \frac{M^2-1}{AM+1}\bigr) = \frac{A+M}{AM+1}$.
- When $u \neq 0$, the pair $(u, w) \in (\mathbb{Z}/A\mathbb{Z})^2 \times (\mathbb{Z}/M\mathbb{Z})^2$ is **nonzero for every $w \in (\mathbb{Z}/M\mathbb{Z})^2$** (including $w = 0$). By (1), every one of the $M^2$ terms satisfies $|\langle \psi | (D_u \otimes D_w) | \psi \rangle|^2 = \frac{1}{AM+1}$. Therefore
$$\operatorname{Tr}\bigl(\sigma_M(u)^\dagger \sigma_M(u)\bigr) = \frac{1}{M} \cdot M^2 \cdot \frac{1}{AM+1} = \frac{M}{AM+1}. \qquad \square$$

---

### Proof of Theorem B (Arbitrary-Factor Mixed $3$-Primary Exclusion)
Let $d = AM$ with $A = 3^e$ ($e \ge 2$), $t = 3^{e-1}$, $3 \nmid M$, $M \ge 2$, and suppose $g = (P_A, U_M) \in S_\psi$ has order $3$ with $P_A = I + t M_0$ ($\operatorname{rank}_{\mathbb{F}_3}(M_0) = 1$, $\operatorname{Tr}(M_0) = 0$) and $U_M \neq I_M$.

1. **Local normalization without centering $M$:** By CRT, a projective Clifford lift of $g$ factors as $V_A \otimes V_M$. Since $g^3 = (I_A, I_M)$, $(V_A \otimes V_M)^3 = V_A^3 \otimes V_M^3$ is a stabilizing projective displacement, hence scalar by Lemma 2.1(1); therefore both $V_A^3$ and $V_M^3$ are scalar. Rescaling $V_M$ by a cube root of a scalar yields $V_M^3 = I_M$ (requiring no centering on $M$, valid whether $M$ is odd or even). On the odd factor $A$, Lemma 2.2(1) centers $V_A$ via a local displacement $D_w \otimes I_M$ (leaving $V_M$ untouched), and Lemma 3.1 conjugates $P_A$ via a local Clifford $U_S \otimes I_M$ to $\bigl(\begin{smallmatrix} 1 & 0 \\ ct & 1 \end{smallmatrix}\bigr)$ ($c \in \{\pm 1\}$), so that $V_A = V_P$ satisfies $V_P |x\rangle = \omega_3^{-cx^2}|x\rangle$ with $V_P^3 = I_A$.

2. **Orthogonal block decomposition:** Let $V_r = E_{\omega_3^r}(Z_A^t) = \operatorname{span}\{|x\rangle : x \equiv r \pmod 3\} \subset \mathbb{C}^A$ for $r \in \{0, 1, 2\}$, so $\mathbb{C}^A = V_0 \oplus V_1 \oplus V_2$, while $V_P$ acts as $1$ on $V_0$ and as $\omega_3^{-c} \neq 1$ on $V_1 \oplus V_2$. Since $(V_P \otimes V_M)\psi = \mu \psi$ ($\mu^3 = 1$), writing $\psi_r := (P_{V_r} \otimes I_M)\psi$ gives $\psi = \psi_0 + \psi_1 + \psi_2$ with
   $$\psi_0 \in V_0 \otimes B_0, \qquad \psi_1 \in V_1 \otimes B_1, \qquad \psi_2 \in V_2 \otimes B_1,$$
   where $B_0 := \ker(V_M - \mu I_M)$ and $B_1 := \ker(V_M - \mu \omega_3^{c} I_M)$ are **orthogonal** eigenspaces of $V_M$ ($B_0 \perp B_1$).

3. **Exact positive-operator norm subtraction:** Define $\rho_{M,r} := \operatorname{Tr}_A(|\psi_r\rangle\langle\psi_r|) \succeq 0$ ($r = 0, 1, 2$). Since $\rho_{M,0}$ is supported on $B_0$ while $\rho_{M,1}, \rho_{M,2}$ are supported on $B_1 \perp B_0$, we have $\rho_{M,0}\rho_{M,1} = \rho_{M,0}\rho_{M,2} = 0$. Furthermore, because $V_0, V_1, V_2$ are mutually orthogonal and $Z_A^t$ acts as $\omega_3^r$ on $V_r$, all cross-terms $\operatorname{Tr}_A(|\psi_r\rangle\langle\psi_s|)$ and $\operatorname{Tr}_A((Z_A^t \otimes I_M)|\psi_r\rangle\langle\psi_s|)$ ($r \neq s$) vanish identically. Hence
   $$\rho_M = \rho_{M,0} + \rho_{M,1} + \rho_{M,2}, \qquad \sigma_M(Z_A^t) = \rho_{M,0} + \omega_3 \rho_{M,1} + \omega_3^2 \rho_{M,2}.$$
   Expanding the Hilbert–Schmidt norms squared using $\rho_{M,0}\rho_{M,1} = \rho_{M,0}\rho_{M,2} = 0$, Hermiticity of $\rho_{M,r}$, and $\omega_3 + \omega_3^2 = -1$, and invoking Theorem A (noting $Z_A^t \neq I_A$ since $t = A/3 < A$):
   $$\operatorname{Tr}(\rho_M^2) = \operatorname{Tr}(\rho_{M,0}^2) + \operatorname{Tr}(\rho_{M,1}^2) + \operatorname{Tr}(\rho_{M,2}^2) + 2\operatorname{Tr}(\rho_{M,1}\rho_{M,2}) = \frac{A+M}{AM+1}, \tag{4}$$
   $$\operatorname{Tr}\bigl(\sigma_M(Z_A^t)^\dagger \sigma_M(Z_A^t)\bigr) = \operatorname{Tr}(\rho_{M,0}^2) + \operatorname{Tr}(\rho_{M,1}^2) + \operatorname{Tr}(\rho_{M,2}^2) - \operatorname{Tr}(\rho_{M,1}\rho_{M,2}) = \frac{M}{AM+1}. \tag{5}$$
   Subtracting (5) from (4) yields
   $$3\operatorname{Tr}(\rho_{M,1}\rho_{M,2}) = \frac{A}{AM+1} \implies \operatorname{Tr}(\rho_{M,1}\rho_{M,2}) = \frac{A}{3(AM+1)}. \tag{6}$$
   Substituting (6) back into (5) yields the exact positive-operator identity:
   $$\operatorname{Tr}(\rho_{M,0}^2) + \operatorname{Tr}\bigl((\rho_{M,1} - \rho_{M,2})^2\bigr) = \frac{M}{AM+1} - \frac{A}{3(AM+1)} = \frac{3M - A}{3(AM+1)}. \tag{7}$$

4. **Strict positivity of $\rho_{M,0}$ and conclusion:** Let $p_r = \operatorname{Tr}(\rho_{M,r}) = \|\psi_r\|^2 \ge 0$, so $p_0 + p_1 + p_2 = 1$. By Lemma 2.2(3) applied to the order-$3$ subgroup $\langle Z_A^t \rangle$,
   $$p_0^2 + p_1^2 + p_2^2 = \frac{1}{3}\left(1 + \frac{2}{AM+1}\right) = \frac{AM+3}{3(AM+1)}. \tag{8}$$
   Since $AM \ge 9 \cdot 2 = 18 > 3$, we have $\frac{AM+3}{3(AM+1)} < \frac{1}{2}$. If $\rho_{M,0} = 0$, then $p_0 = 0$ and $p_1 + p_2 = 1$, forcing $p_0^2 + p_1^2 + p_2^2 \ge \frac{1}{2}$, a contradiction. Thus $\rho_{M,0} \neq 0$, so $\operatorname{Tr}(\rho_{M,0}^2) > 0$. Because $\rho_{M,1} - \rho_{M,2}$ is Hermitian, $\operatorname{Tr}((\rho_{M,1} - \rho_{M,2})^2) \ge 0$, so (7) forces $3M - A > 0$, i.e., **$A < 3M$ (equivalently $3^{e-1} < M$)**. $\square$

### Proof of Corollaries B.1 and B.2
- **Corollary B.1:** Adding (6) to (5) gives $\sum_{r=0}^2 \operatorname{Tr}(\rho_{M,r}^2) = \frac{A + 3M}{3(AM+1)}$. Since $\operatorname{rank}(\rho_{M,0}) \le \dim B_0$ and $\operatorname{rank}(\rho_{M,1}), \operatorname{rank}(\rho_{M,2}) \le \dim B_1$, Cauchy–Schwarz and (8) give
  $$\frac{A + 3M}{3(AM+1)} = \sum_{r=0}^2 \operatorname{Tr}(\rho_{M,r}^2) \ge \frac{p_0^2}{\dim B_0} + \frac{p_1^2 + p_2^2}{\dim B_1} \ge \frac{p_0^2 + p_1^2 + p_2^2}{\max(\dim B_0, \dim B_1)} = \frac{AM+3}{3(AM+1)\max(\dim B_0, \dim B_1)},$$
  hence $AM + 3 \le (A + 3M)\max(\dim B_0, \dim B_1)$. If $U_M$ has active support $M_{\mathrm{act}} = M \ge 4$ ($3 \nmid M$), every prime-power factor of $M$ has $|\operatorname{Tr}(V_{b_i}^j)| = 1$ ($j = 1, 2$) by Lemma 2.3(1), so $|\operatorname{Tr}(V_M^j)| = 1$ and $\max(\dim B_0, \dim B_1) \le \frac{M+2}{3}$, yielding $3(AM+3) \le (A+3M)(M+2) \iff 2A(M-1) \le 3(M^2 + 2M - 3) = 3(M-1)(M+3) \iff A \le \frac{3}{2}(M+3)$.
- **Corollary B.2 ($M = 2$, $d = 2A$):** Here $V_M$ has two $1$-dimensional eigenspaces $B_0 = \mathbb{C}|v_0\rangle$, $B_1 = \mathbb{C}|v_1\rangle$ (and one $0$-dimensional eigenspace), so $\rho_2 = p_0 |v_0\rangle\langle v_0| + (1-p_0)|v_1\rangle\langle v_1|$ gives $p_0^2 + (1-p_0)^2 = \operatorname{Tr}(\rho_2^2) = \frac{A+2}{2A+1}$, hence $2p_0(1-p_0) = \frac{A-1}{2A+1}$. Because $V_M$ permutes the three Pauli operators $X_2, Y_2, Z_2$ transitively (up to signs) while fixing $|v_0\rangle\langle v_0|$, $\sum_{P \in \{X_2, Y_2, Z_2\}} |\langle v_0 | P | v_0 \rangle|^2 = 2\operatorname{Tr}((|v_0\rangle\langle v_0|)^2) - 1 = 1$ forces $|\langle v_0 | X_2 | v_0 \rangle| = \frac{1}{\sqrt{3}}$ and $\langle v_1 | X_2 | v_1 \rangle = -\langle v_0 | X_2 | v_0 \rangle$ (as $\operatorname{Tr}(X_2) = 0$). Writing $z := \omega_3 p_1 + \omega_3^2 p_2$, we obtain $\langle \psi | (Z_A^t \otimes I_2) | \psi \rangle = p_0 + z$ and $\langle \psi | (Z_A^t \otimes X_2) | \psi \rangle = \pm \frac{1}{\sqrt{3}}(p_0 - z)$. By (1), $|p_0 + z|^2 = \frac{1}{2A+1}$ and $|p_0 - z|^2 = \frac{3}{2A+1}$; subtracting yields
  $$\frac{2}{2A+1} = |p_0 - z|^2 - |p_0 + z|^2 = -4 p_0 \operatorname{Re}(z) = 2 p_0 (p_1 + p_2) = 2 p_0 (1 - p_0) = \frac{A-1}{2A+1} \implies A = 3,$$
  directly excluding every $A = 3^e \ge 9$. $\square$

---

## 5. Proof of Theorem C using Wang's two estimates

**Wang's Case 3a estimate (R240).** Write $A=3t$, $t=3^{e-1}$, $e\ge2$, and $M=ac$ with active product $a=M_{\rm act}\ge2$ and inactive product $c=M_{\rm inact}$. Take a rank-one principal order-three action on $A$ paired with an order-three action on the active factors as in B. On $A$ the centered shear has two eigenvalues with multiplicities $t,2t$ from the three residue classes. On $a$ both nontrivial powers have trace of modulus one by the product rule and Lemma 2.3(1). The three multiplicities therefore form a balanced triple as in that lemma, so their sum is $a$ and their spread is at most one. A joint product eigenvalue on the $Aa$ subsystem consequently has multiplicity $t n_i+2t n_j\le t(a+1)$, since $n_i+2n_j=a+n_j-n_k$ for the three different indices. The fixed Weyl subgroup there has size $A^2/3=3t^2$ from the shear kernel and the trivial fixed subgroup on each active factor. On the inactive product the action is projectively trivial by the fixed-Weyl phase condition. Lemma 2.2(2) gives
$$t(a+1)(3ta+3t^2c)\ge 3t^2(3tac+1),\qquad
(a+1)(a+tc)\ge3tac+1.\tag{W}$$
This is the Case 3a inequality. The derivation works for a single active prime power and for $e=2$. Rearranging gives
$$t\le\frac{a^2+a-1}{(2a-1)c}<\frac{a}{c}\le M,$$
where the strict gap before division by $(2a-1)c$ is $(a-1)^2$. At full activity this also gives $t\le(M^2+M-1)/(2M-1)<(M+3)/2$ for $M\ge2$. For $M=2$ it gives $t\le5/3$. Thus the exclusions in B and its corollaries already follow from (W), independently of the contraction identities in Section 4.

Let $d = a_1 a_2 \ge 4$ where $a_1 = p_1^{e_1}$ and $a_2 = p_2^{e_2}$ are prime powers with distinct primes $p_1, p_2$ and $e_1, e_2 \ge 1$. By Proposition 2.5, any odd-order subgroup $H \le S_\psi$ is abelian; hence $H$ is cyclic if and only if for every odd prime $q$, its $q$-torsion $H[q] = \{h \in H : h^q = 1\}$ has order at most $q$ (i.e., $H$ contains no subgroup $E \cong C_q \times C_q$).

Fix an odd prime $q$ and assume without loss of generality that $a_1 < a_2$ when $q \nmid d$, or that $a_1 = q^{e_1}$ when $q \mid d$.

1. **Case $q \nmid d$:** Consider the projection $\pi_2 : H[q] \to \mathrm{SL}(2, \mathbb{Z}/a_2\mathbb{Z})$. Any nontrivial element of $\ker(\pi_2)$ is a pure-local order-$q$ symmetry on $a_1$ with $a_1 < a_2$ and $q \neq p_1$, which is impossible by Lemma 2.3(1). Thus $\pi_2$ is injective. Since $q \neq p_2$, the Sylow $q$-subgroup of $\mathrm{SL}(2, \mathbb{Z}/a_2\mathbb{Z})$ injects modulo $p_2$ into $\mathrm{SL}(2, \mathbb{F}_{p_2})$ and is cyclic by Lemma 2.4. Hence $|H[q]| \le q$.

2. **Case $q \mid d$ with ($q \ge 5$ or $e_1 = 1$):** Here $a_1 = q^{e_1}$ and $q \nmid a_2$. Consider $\pi_2 : H[q] \to \mathrm{SL}(2, \mathbb{Z}/a_2\mathbb{Z})$. Any nontrivial element of $\ker(\pi_2)$ is a pure-local order-$q$ symmetry on $a_1 = q^{e_1}$: if $e_1 = 1$, Lemma 2.3(2) excludes it (as $d = q a_2 > 3$); if $e_1 \ge 2$ and $q \ge 5$, Lemma 2.3(4) forces it into the top congruence layer, where Lemma 2.3(3) excludes it. Thus $\pi_2$ is injective into the cyclic Sylow $q$-subgroup of $\mathrm{SL}(2, \mathbb{Z}/a_2\mathbb{Z})$, giving $|H[q]| \le q$.

3. **Case $q = 3$, $d = 3^e b$ with $e \ge 2$, $3 \nmid b$, $b = p_2^{e_2}$:** Write $A = 3^e$ and $t = 3^{e-1} \ge 3$.
   - **Subcase 3a ($A < b$):** Consider $\pi_b : H[3] \to \mathrm{SL}(2, \mathbb{Z}/b\mathbb{Z})$. Any nontrivial element $g \in \ker(\pi_b)$ is pure-local on $A = 3^e$. By Lemma 2.3(3), $g$ cannot be principal; hence by Lemma 2.3(4), $g$ is nonprincipal with eigenspace multiplicity $m \le t + 1 \le 3^e/2$ (as $t \ge 3 \implies 3t - 2(t+1) = t - 2 > 0$). Since $A < b$, Lemma 2.2(2) with $K = \{0\}$ requires $m \ge \operatorname{rank}(\rho_A) > A/2$, a contradiction. Thus $\pi_b$ is injective into the cyclic Sylow $3$-subgroup of $\mathrm{SL}(2, \mathbb{Z}/b\mathbb{Z})$, so $|H[3]| \le 3$.
   - **Subcase 3b ($A > b$, the dominant $3$-primary regime):** Suppose for contradiction that $H[3]$ contains an elementary abelian subgroup $E \cong C_3 \times C_3$.
     - Because $3 \nmid b$, the Sylow $3$-subgroup of $\mathrm{SL}(2, \mathbb{Z}/b\mathbb{Z})$ is cyclic (Lemma 2.4), so $\pi_b(E)$ has order dividing $3$, and therefore $\ker(\pi_b|_E)$ has order at least $3$. Pick a nontrivial element $h_1 = (U_A, I_b) \in \ker(\pi_b|_E)$.
     - By Lemma 2.3(3), $U_A$ cannot be principal, so by Lemma 2.3(4), $U_A$ is nonprincipal with fixed Weyl subgroup size $|K_A(U_A)| = 3$ and maximum eigenspace multiplicity $m \le t + 1$.
     - Applying Fixed-Weyl-Subgroup Twirling (Lemma 2.2(2)) to $h_1 = (U_A, I_b)$ with subsystem $A = 3t$, complement $b$, and $|K_A(U_A)| = 3$ yields
       $$(t+1)(3t + 3b) \ge 3(3tb + 1) \iff (t+1)(t+b) \ge 3tb + 1 \iff (2t - 1)b \le t^2 + t - 1.$$
       Multiplying by $3$ and comparing against $3t(2t-1)$ gives, for **every** $t = 3^{e-1} \ge 3$,
       $$3t(2t-1) - 3(t^2 + t - 1) = 3t^2 - 6t + 3 = 3(t-1)^2 > 0 \implies 3b \le \frac{3(t^2+t-1)}{2t-1} < 3t = A. \tag{9}$$
     - Next, consider $\pi_A|_E : E \to \mathrm{SL}(2, \mathbb{Z}/A\mathbb{Z})$. Any nontrivial element of $\ker(\pi_A|_E)$ would be a pure-local order-$3$ element on $b$ with $b < A$ and $3 \nmid b$, impossible by Lemma 2.3(1). Hence $\pi_A(E) \cong C_3 \times C_3$ embeds faithfully into $\mathrm{SL}(2, \mathbb{Z}/A\mathbb{Z})$ and contains the nonprincipal element $U_A$, so $\pi_A(E)$ is a **mixed** subgroup in the sense of Lemma 3.1.
     - By Lemma 3.1(2), $E$ contains an element $h_2 = (P_A, U_b)$ where $P_A = I + t M_0 \in \Gamma(t)$ has $\operatorname{rank}_{\mathbb{F}_3}(M_0) = 1$, $\operatorname{Tr}(M_0) = 0$. Moreover $U_b \neq I_b$ (since a pure-local principal element $(P_A, I_b)$ is excluded by Lemma 2.3(3)).
     - Apply Wang's (W) to $h_2$. Here $a=b$ is a single active prime power and $c=1$, so $(b+1)(b+t)\ge3tb+1$.
     - By (9), $b<t$, so $b^2+b\le tb$ for these integers. Then $(b+1)(b+t)-(3tb+1)=b^2+b+t-1-2tb\le t-1-tb<0$, a contradiction. This closing step uses only Wang's estimates and the group reduction.

Therefore $|H[q]| \le q$ for every odd prime $q$, proving that $H$ is cyclic for every two-prime-power dimension $d = p_1^{e_1} p_2^{e_2} \ge 4$. $\square$

---

## 6. Proof of Theorem D (General Odd-Prime Principal Fiber-Collision Bound)

Let $p$ be an odd prime, $L = p^e$ ($e \ge 2$), $p \nmid D$ ($D \ge 2$), $d = LD$, and $T = p^{e-1}(\mathbb{Z}/L\mathbb{Z})^2 \cong \mathbb{F}_p^2$. The commuting operators $\{D_u : u \in T\}$ decompose $\mathbb{C}^L = \bigoplus_{\chi \in \widehat{T}} W_\chi$ into $p^2$ mutually orthogonal subspaces. Write $\psi = \sum_{\chi \in \widehat{T}} \psi_\chi$ ($\psi_\chi \in W_\chi \otimes \mathbb{C}^D$) and $\rho_{D,\chi} := \operatorname{Tr}_L(|\psi_\chi\rangle\langle\psi_\chi|) \succeq 0$. Then for every $u \in T$,
$$\sigma_D(u) := \operatorname{Tr}_L\bigl((D_u \otimes I_D)|\psi\rangle\langle\psi|\bigr) = \sum_{\chi \in \widehat{T}} \chi(u)\,\rho_{D,\chi}.$$
Averaging $\operatorname{Tr}\bigl(\sigma_D(u)^\dagger \sigma_D(u)\bigr)$ over $u \in T$ by character orthogonality on $T$ (LHS) and evaluating each term by **Theorem A** (RHS: one $u = 0$ term equal to $\frac{L+D}{LD+1}$ and $p^2 - 1$ nonzero terms each equal to $\frac{D}{LD+1}$) yields
$$\sum_{\chi \in \widehat{T}} \operatorname{Tr}(\rho_{D,\chi}^2) = \frac{1}{p^2} \sum_{u \in T} \operatorname{Tr}\bigl(\sigma_D(u)^\dagger \sigma_D(u)\bigr) = \frac{1}{p^2}\left(\frac{L+D}{LD+1} + (p^2-1)\frac{D}{LD+1}\right) = \frac{L + p^2 D}{p^2(LD+1)}. \tag{10}$$
Now suppose a purely principal subgroup $E \cong C_p^r \le \Gamma(p^{e-1})$ acts on $L$ via quadratic phase functions $\Psi : \widehat{T} \to \mathbb{F}_p^r$ (as in Lemma 2.3(3)) paired with a commuting action on $D$ decomposing $\mathbb{C}^D = \bigoplus_{y \in \mathbb{F}_p^r} B_y$ into mutually orthogonal joint eigenspaces. Joint eigenvector invariance of $\psi$ places each $\rho_{D,\chi}$ inside $\operatorname{End}(B_{\Psi(\chi)})$ (up to a global shift in $\mathbb{F}_p^r$). Consequently, $\rho_{D,\chi}\rho_{D,\chi'} = 0$ whenever $\Psi(\chi) \neq \Psi(\chi')$. Expanding $\operatorname{Tr}(\rho_D^2) = \operatorname{Tr}\!\bigl((\sum_\chi \rho_{D,\chi})^2\bigr)$ and subtracting (10) gives
$$\sum_{y \in \mathbb{F}_p^r} \sum_{\substack{\chi, \chi' \in F_y \\ \chi \neq \chi'}} \operatorname{Tr}(\rho_{D,\chi}\rho_{D,\chi'}) = \operatorname{Tr}(\rho_D^2) - \sum_{\chi \in \widehat{T}} \operatorname{Tr}(\rho_{D,\chi}^2) = \frac{L+D}{LD+1} - \frac{L + p^2 D}{p^2(LD+1)} = \frac{(p^2 - 1)L}{p^2(LD+1)},$$
where $F_y = \Psi^{-1}(y)$ has cardinality $k_y = |F_y| \le k_{\max}$. Inside each fiber $F_y$, summing $\operatorname{Tr}((\rho_{D,\chi} - \rho_{D,\chi'})^2) \ge 0$ over all unordered pairs $\{\chi, \chi'\} \subset F_y$ gives
$$\sum_{\substack{\chi, \chi' \in F_y \\ \chi \neq \chi'}} \operatorname{Tr}(\rho_{D,\chi}\rho_{D,\chi'}) \le (k_y - 1) \sum_{\chi \in F_y} \operatorname{Tr}(\rho_{D,\chi}^2) \le (k_{\max} - 1) \sum_{\chi \in F_y} \operatorname{Tr}(\rho_{D,\chi}^2).$$
Summing over $y \in \mathbb{F}_p^r$ and applying (10) yields
$$\frac{(p^2 - 1)L}{p^2(LD+1)} \le (k_{\max} - 1)\frac{L + p^2 D}{p^2(LD+1)} \iff (p^2 - k_{\max}) L \le (k_{\max} - 1) p^2 D. \qquad \square$$

---

## 7. Proof of Theorem E (Reduction and examples)

### Proof of Theorem E(1)
Let $d = \prod_{i=1}^s a_i$ ($a_i = p_i^{e_i}$ distinct prime powers) and let $E \cong C_q \times C_q \le S_\psi$ ($q$ odd prime) have cyclic projection $|\pi_i(E)| \le q$ on every factor $a_i$. Collect all inactive factors ($|\pi_i(E)| = 1$) into $M_0$. Each active factor $a_i$ ($|\pi_i(E)| = q$) has a unique kernel $\ker(\pi_i|_E) \le E$ of order $q$. Grouping active factors sharing the same kernel produces pairwise coprime factors $M_1, \dots, M_r$ ($1 \le r \le q+1$, since $E \cong \mathbb{F}_q^2$ has $q+1$ one-dimensional subspaces) such that $E$ acts on $M_j$ via a cyclic quotient $\alpha_j : E \twoheadrightarrow C_q$ with pairwise distinct kernels $\ker(\alpha_j)$. Clearly $r \ge 2$ since $E$ is faithful on $d$.

We show $r = 2$ is impossible. If $r = 2$, then $d = M_0 M_1 M_2$ and $E = \langle (I_{M_0}, U_1, I_{M_2}), (I_{M_0}, I_{M_1}, U_2) \rangle$ contains two pure-local order-$q$ elements supported on $M_1$ and $M_2$ respectively. Without loss of generality $M_1 < M_2$, so $M_1 < M_0 M_2 = d/M_1$.
- If $q \nmid M_1$, then every prime-power factor of $M_1$ satisfies $|\operatorname{Tr}(V_{a_i}^j)| = 1$ ($1 \le j < q$) by Lemma 2.3(1), hence $|\operatorname{Tr}(U_1^j)| = 1$ and $m_{\max}(U_1) \le m(M_1, q) \le M_1/2$ (checking $M_1 = 2 \implies m = 1 = M_1/2$ and $M_1 \ge 4 \implies (M_1 + q - 1)/q \le M_1/2$ since $q \ge 3$), contradicting $\operatorname{rank}(\rho_{M_1}) > M_1/2$ (Lemma 2.2(2)).
- If $q \mid M_1$, write $M_1 = q^f N$ ($q \nmid N$). Since $|\pi_{q^f}(E)| = q$:
  - If $N = 1$, $U_1$ is pure-local on $q^f$ with $q^f < d/q^f$: excluded by Lemma 2.3(2) ($f=1$), Lemma 2.3(3)–(4) ($q \ge 5, f \ge 2$), and Subcase 3a of Theorem C ($q = 3, f \ge 2$).
  - If $N \ge 2$, then $N \equiv \pm 1 \pmod q$ ($N \ge 2$ for $q=3$, $N \ge q-1 \ge 4$ for $q \ge 5$), so $|\operatorname{Tr}(U_N^j)| = 1$ ($1 \le j < q$), while on $q^f$ the multiplicities of $U_{q^f}$ are majorized by $(2k, \dots, 2k, k, 0, \dots, 0)$ with $k = q^{f-1}$ (since $|\ker(g^j - I)| \le q^{2f-1}$, equality giving the quadratic-phase shear multiplicities and $|\ker(g^j-I)| \le q^{2f-2}$ giving each multiplicity $\le (qk + (q-1)k)/q < 2k$). Pairing with the balanced tuple of $N$ yields $m_{\max}(U_1) \le k(N+1)$ when $q = 3$ (which is $\le \frac{3kN}{2} = \frac{M_1}{2}$ for all $N \ge 2$). For $q \ge 5$, Parseval gives $\sum_r (n_r - M_1/q)^2 = q^{-1} \sum_{j=1}^{q-1} |\operatorname{Tr}(U_1^j)|^2 \le \frac{q-1}{q} q^{2f-1}$, so Cauchy–Schwarz gives $(n_{\max} - M_1/q)^2 \le \frac{(q-1)^2}{q^2} q^{2f-1}$ and hence, using $q^f = M_1/N \le M_1/4$,
    $$m_{\max}(U_1) \le \frac{M_1}{q} + \frac{q-1}{q\sqrt{q}} q^f \le M_1\left(\frac{1}{q} + \frac{q-1}{4 q\sqrt{q}}\right) \le M_1\left(\frac{1}{5} + \frac{1}{5\sqrt{5}}\right) < \frac{3}{10} M_1 < \frac{M_1}{2},$$
    contradicting $\operatorname{rank}(\rho_{M_1}) > M_1/2$ in every case!
Thus $r \ge 3$. $\square$

### Proof of Theorem E(2) and E(3)
(2) Let $\Pi = \frac{1}{d}\sum_{u \in (\mathbb{Z}/d\mathbb{Z})^2} c_u D_u$ be any Hermitian operator with $c_0 = 1$ and $|c_u|^2 = \frac{1}{d+1}$ for all $u \neq 0$ (without assuming $\Pi \succeq 0$ or $\Pi^2 = \Pi$). Using $\frac{1}{d^2}\sum_{v} (D_v D_u D_v^\dagger) \otimes (D_v D_{u'} D_v^\dagger) = \delta_{u', -u} D_u \otimes D_{-u}$ and $\sum_u D_u \otimes D_{-u} = d\,\mathbb{S}$ (where $\mathbb{S}$ is the swap operator on $\mathbb{C}^d \otimes \mathbb{C}^d$),
$$\frac{1}{d^2} \sum_v (D_v \Pi D_v^\dagger)^{\otimes 2} = \frac{1}{d^2} \sum_u |c_u|^2 D_u \otimes D_{-u} = \frac{1}{d^2}\left(I \otimes I + \frac{d\,\mathbb{S} - I \otimes I}{d+1}\right) = \frac{I \otimes I + \mathbb{S}}{d(d+1)}.$$

**Heuristic observation, outside Theorem E.** For a block of trace $p_k$ and rank at most $m_k$, purity is at least $p_k^2/m_k$. The script compares sums of these bounds with the prescribed purity $(S+d/S)/(d+1)$ for three single factors $S$ and their complements. For triples $(4,5,7)$, $(5,7,11)$ and $(101,103,107)$ it uses respective weights $(.45,.30,.25)$, $(.37,.37,.26)$ and $(1/3,1/3,1/3)$. The six scalar tests leave slack for each specified triple. They give no simultaneous realization of the matrix constraints. They also say nothing conclusive about all fixed-Weyl twirls, all cross-factor norm constraints or an asymptotic sequence of coprime triples. The possibility that these simple purity tests alone will be insufficient in balanced examples is a heuristic.

(3) On $\mathbb{C}^2 \otimes \mathbb{C}^2 \otimes \mathbb{C}^2$, set $U_2 = \frac{1}{\sqrt{2}}\bigl(\begin{smallmatrix} 1 & 1 \\ i & -i \end{smallmatrix}\bigr)$, which satisfies $U_2 Z U_2^\dagger = Y$, $U_2 Y U_2^\dagger = X$, $U_2 X U_2^\dagger = Z$ (order $3$ in $\mathrm{PC}(2)$, corresponding to $\bigl(\begin{smallmatrix} 0 & 1 \\ 1 & 1 \end{smallmatrix}\bigr) \in \mathrm{SL}(2, \mathbb{F}_2)$). Its two normalized eigenstates are $|u_\pm\rangle$, eigenstates of $\frac{1}{\sqrt{3}}(X+Y+Z)$ with eigenvalues $\pm 1$, having $U_2$-eigenvalues $1$ and $e^{-2\pi i/3}$ (after phase normalization $U_2^3 = I_2$). Thus both $U_2 \otimes U_2^\dagger \otimes I_2$ and $I_2 \otimes U_2 \otimes U_2^\dagger$ act as $+1$ on the $2$-dimensional subspace $\operatorname{span}\{|u_+\rangle^{\otimes 3}, |u_-\rangle^{\otimes 3}\}$. Setting $p_0 = \frac{3+\sqrt{3}}{6}$, $p_1 = \frac{3-\sqrt{3}}{6}$ and expanding $\psi_{\mathrm{Hoggar}} = \sqrt{p_0}\,|u_+\rangle^{\otimes 3} - \sqrt{p_1}\,|u_-\rangle^{\otimes 3}$ in the computational basis yields the exact Gaussian-integer vector
$$\psi_{\mathrm{Hoggar}} = \frac{1}{\sqrt{12}}\bigl(2,\, 1+i,\, 1+i,\, 0,\, 1+i,\, 0,\, 0,\, -1+i\bigr)^\top.$$
Direct exact arithmetic over $\mathbb{Q}(i)$ (verified exhaustively in `verify_all.py`) confirms $\|\psi_{\mathrm{Hoggar}}\|^2 = 1$, $(U_2 \otimes U_2^\dagger \otimes I_2)\psi_{\mathrm{Hoggar}} = \psi_{\mathrm{Hoggar}}$, $(I_2 \otimes U_2 \otimes U_2^\dagger)\psi_{\mathrm{Hoggar}} = \psi_{\mathrm{Hoggar}}$, and $|\langle \psi_{\mathrm{Hoggar}}, (P_1 \otimes P_2 \otimes P_3)\psi_{\mathrm{Hoggar}} \rangle|^2 = \frac{1}{9}$ for all $63$ non-identity tensor products $P_1 \otimes P_2 \otimes P_3 \in \{I, X, Y, Z\}^{\otimes 3} \setminus \{I^{\otimes 3}\}$. $\square$

---

## References

1. D. M. Appleby, *SIC-POVMs and the Extended Clifford Group*, J. Math. Phys. 46 (2005), 052107, `https://arxiv.org/abs/quant-ph/0412001`.
2. H. Zhu, *SIC POVMs and Clifford groups in prime dimensions*, J. Phys. A 43 (2010), 305305, `https://arxiv.org/abs/1003.3591`.
3. H. Zhu, Y. S. Teo, and B.-G. Englert, *Structure of Two-qubit Symmetric Informationally Complete POVMs*, Phys. Rev. A 82 (2010), 042308, `https://arxiv.org/abs/1008.1138`.
4. M. Appleby, S. T. Flammia, and G. S. Kopp, *A Constructive Approach to Zauner's Conjecture via the Stark Conjectures* (§3.3.2), `https://arxiv.org/abs/2501.03970`.
5. X. Wang, *Odd-Order Clifford Stabilizers of Cyclic Weyl–Heisenberg SIC Fiducials* (R233) and pinned supplements (R237, R239, R240, R269, R274), `https://github.com/vexpaer/justsomepaper/tree/1563cc27a198d0d1374f8896bda58231c3d121a4/papers/wh29-order15-fusion-frames/odd-order-stabilizers`.
