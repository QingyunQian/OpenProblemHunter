# Intrinsically Mixed Fracton Order Produced by Local Decoherence

**Partial result for PC-013749 · revised reference class**

---

## Executive Summary and Main Result

We give a general algebraic-microscopic construction and two explicit, exactly solvable three-dimensional bosonic Pauli stabilizer lattice realizations—a flagship **Type-II fractal** intrinsically mixed fracton order (IMFO), the **decohered twisted Haah's code** $\rho_{\mathrm{Haah}}^F$, and a complementary **Type-I foliated** IMFO, the **decohered fermionic X-cube model** $\rho_{\mathrm{fXC}}$ (which is also reachable by a finite-depth local quantum channel directly from the ordinary bosonic X-cube ground state).

Our main results are summarized in the following theorem:

> **Main result (lattice construction and a restricted channel obstruction).**
> There exists a local bosonic Pauli stabilizer Hamiltonian $H_{\mathrm{Haah}}^F = -\sum_{\lambda \in \mathbb{Z}^3}(A_\lambda + \tilde{B}_\lambda)$ on a 3D cubic lattice (two qubits per vertex) whose gapped ground state $|\Psi_0\rangle$ exhibits Type-II fracton order, together with a translation-invariant, commuting, finite-depth local Pauli dephasing channel $\mathcal{E}_p = \bigcirc_{\lambda,\alpha} \mathcal{E}_{\lambda,\alpha;p}$ (support radius $r_0 = 1$, exact circuit depth $\le 54$), such that at maximal decoherence $p = 1/2$ the resulting mixed state $\rho_{\mathrm{Haah}}^F = \mathcal{E}_{1/2}(|\Psi_0\rangle\langle\Psi_0|)$ satisfies:
> 1. **Retained restricted-mobility excitations:** $\rho_{\mathrm{Haah}}^F$ retains an infinite $\mathbb{Z}\mathcal{T}$-module $S_{\mathrm{str}}(\rho_{\mathrm{Haah}}^F) \cong R/I$ ($R = \mathbb{F}_2[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$, $I = (f_1, f_2)$) of unbreakable, strongly deconfined excitations in which **every** nontrivial sector is a completely immobile Type-II fractal fracton (zero mobile particles, zero planons, zero lineons).
> 2. **Complete invisibility to every remaining remote detector:** Every surviving strong fracton excitation $a \in S_{\mathrm{str}}(\rho_{\mathrm{Haah}}^F)$ is strictly transparent ($\Theta_{\mathrm{str}} \equiv 0$): for **every** unitary operator $D$ satisfying the strong-symmetry condition $D\rho_{\mathrm{Haah}}^F = e^{i\phi}\rho_{\mathrm{Haah}}^F$ and every open fracton move operator $M$, $D M D^\dagger M^\dagger \rho_{\mathrm{Haah}}^F = +\rho_{\mathrm{Haah}}^F$. On any periodic 3-torus $T^3$, all $k_{\mathrm{cl}}(L)$ surviving non-contractible strong logicals mutually commute, yielding subextensive classical memory ($k_{\mathrm{cl}} = 6, 2, 14, 2, 6, 2, 30$ for $L=2,\dots,8$) and zero quantum coherent logical qubits ($k_q = 0$).
> 3. **Fermionic fracton self-statistical anomaly:** The elementary surviving fracton $a^* = [1] \in R/I$ carries a universal fermionic self-exchange anomaly $\theta_{a^*} = -1$ diagnosed in all three coordinate planes ($yz$, $zx$, $xy$) by six-step fractal windmill processes $U_\theta = M_3^\dagger M_2 M_1^\dagger M_3 M_2^\dagger M_1$ obeying $U_\theta \mathcal{E}_p(|\Psi_0\rangle\langle\Psi_0|) = -\mathcal{E}_p(|\Psi_0\rangle\langle\Psi_0|)$ for **all** $p \in [0, 1]$, together with exact origin-cleaning strong symmetries $S_{ij} \in \mathcal{S}_{\mathrm{str}}$. The pure-state sector interpretation uses the remote-detectability assumption of §1.
> 4. **Restricted comparison.** Theorem C gives a uniform trace-distance lower bound against all convex mixtures of uniformly shallow product-input preparations, including correlated classical memories. Theorem D separately excludes exact two-way conversion through **any pure state**, also with a mixed factor in that convex class. Unrestricted mixed factors remain open.

Selected finite instances of the lattice identities and commutant calculations are checked by `verify_all.py` (outputs recorded verbatim in `verification_output.txt`).

---

## 1. Algebraic Theory of Fracton Fusion, Mobility, Remote Detectors, and Mixed States

### 1.1 Pure-State Fracton Algebraic Data and the Excitation-Detector Principle

Consider a local bosonic lattice Hamiltonian $H$ on $\mathbb{Z}^3$ with finite-dimensional on-site Hilbert spaces, discrete translation group $\mathcal{T} \cong \mathbb{Z}^3$, and a uniform bulk energy gap above a unique ground state $|\Psi_0\rangle$ on infinite space $\mathbb{R}^3$. Following Pai–Hermele [6], Song–Tantivasadakarn–Shirley–Hermele [4], and Wickenden–Shirley–Beaudry–Hermele [2, 3], the universal excitation structure of an Abelian point-like fracton order is encoded in the tuple $(S, \mathcal{K}, D, \Theta, \theta_{\mathrm{stat}})$:

1. **Fusion and mobility module ($S$):** Superselection sectors (equivalence classes of finitely supported excitations modulo locally createable excitations) form an Abelian group $S$ equipped with a $\mathcal{T}$-action, making $S$ a finitely generated module over the Laurent polynomial group ring $\mathbb{Z}\mathcal{T} \cong \mathbb{Z}[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ (or over $R = \mathbb{F}_2[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ for $\mathbb{Z}_2$-order excitations). The stabilizer subgroup $\mathcal{T}_a = \{\mathbf{t} \in \mathcal{T} : \mathbf{t} \cdot a = a\}$ classifies conventional mobility:
   - $\operatorname{rank}(\mathcal{T}_a) = 3$: fully mobile 3D particle;
   - $\operatorname{rank}(\mathcal{T}_a) = 2$: planon mobile in a 2D plane;
   - $\operatorname{rank}(\mathcal{T}_a) = 1$: lineon mobile along a 1D line;
   - $\operatorname{rank}(\mathcal{T}_a) = 0$: immobile fracton.
2. **Fractional mobility cones ($\mathcal{K}$):** Even when $\mathcal{T}_a = \{0\}$, a fracton $a \in S$ may split into multiple excitations escaping to infinity inside a closed convex **mobility cone** $K \subset \mathbb{R}^3$ [4]: there exists a finite region $\mathscr{C}$ such that for every $n \in \mathbb{N}$, $a$ is equivalent in $S$ to an excitation pattern supported inside $(\mathscr{C} + K) \setminus (-n, n)^3$. A trivial sector has $K = \emptyset$; a 1D mobile excitation has 1D ray cones $\pm \mathrm{cone}(\hat{\mu})$; a genuine fracton admits only 2D or 3D mobility cones.
3. **Generalized braiding / remote detectors ($D, \Theta$):** A **remote detector** $d \in D$ is an equivalence class of unitary operators supported at spatial infinity (or on arbitrarily large closed shells/cages/membranes/fractals $\Gamma$ surrounding a finite region $B_1$ at distance $R \gg 1$) that preserve the ground state up to a phase ($D(\Gamma)|\Psi_0\rangle = e^{i\phi_d}|\Psi_0\rangle$) and diagnose the superselection sector $a \in S$ enclosed inside $B_1$ via the bilinear **remote-detection pairing** [2]:
   $$\Theta : S \times D \longrightarrow \mathbb{R}/\mathbb{Z}, \qquad D(\Gamma) |\Psi_a\rangle = e^{i(\phi_d + 2\pi \Theta(a, d))} |\Psi_a\rangle.$$
   Compatibility with mobility requires $\Theta(\mathbf{t}\cdot a, \mathbf{t}\cdot d) = \Theta(a, d)$ and locality of remote detection. For any pure gapped ground state of a local bosonic Hamiltonian, the **Principle of Remote Detectability** [17, 18, 2] asserts that $\Theta$ is left-nondegenerate:
   $$\forall a \in S \setminus \{0\}, \quad \exists d \in D \quad \text{such that} \quad \Theta(a, d) \neq 0 \pmod{1}.$$
   The stronger **Excitation-Detector Principle** [2] further demands right-nondegeneracy (every nontrivial detector detects some excitation).
4. **Universal self-statistics invariants ($\theta_{\mathrm{stat}}$):** Given a sector $a \in S$ admitting three pairwise disjointly escaping mobility cones $K_1, K_2, K_3$ rooted at a common center $c_0$ (a **windmill** geometry [4]), let $M_i$ ($i = 1, 2, 3$) be local-move operators supported along $K_i$ transferring $a$ at $c_0$ to a far-away excitation pattern $\eta_i \subset K_i$ (at distance $\ge l \gg 1$ from $c_0$ and from $K_j$ for $j \neq i$). The six-step exchange operator
   $$U_\theta := M_3^\dagger M_2 M_1^\dagger M_3 M_2^\dagger M_1$$
   returns all excitations to their initial configuration with every operator appearing alongside its exact adjoint, cancelling all non-universal local phase ambiguities and defining the universal **fracton self-statistics** $\theta_a \in U(1)$ via $U_\theta |\Psi_0\rangle = \theta_a |\Psi_0\rangle$ [4]. For planons or mobile particles, this reduces to the Levin–Wen T-junction exchange process [17].

### 1.2 Extension to Mixed States: Strong Symmetries, Transparent Sectors, and FDLC Equivalence

For a mixed state $\rho$ on a 3D bosonic lattice, unitary generalized symmetries split into **strong symmetries** ($W \rho = e^{i\phi} \rho$) and **weak symmetries** ($W \rho W^\dagger = \rho$) [12, 13, 14, 1]. Following Wang–Wu–Wang [12], Ellison–Cheng [14], and Kobayashi–Prem–Yu [1]:

- A **closed strong generalized symmetry** is a unitary operator $W(\Gamma)$ supported on a closed contractible geometry $\Gamma$ (loop, cage, membrane, or closed fractal boundary) satisfying $W(\Gamma)\rho = e^{i\phi}\rho$.
- An **open strong excitation operator** $M(\Sigma)$ is a truncation of a closed strong symmetry to an open region $\Sigma$ whose boundary $\partial \Sigma$ separates into well-separated excitation regions $\{B_k\}$, such that $M(\Sigma)$ preserves all local reduced density matrices of $\rho$ away from $\partial \Sigma$ and any two operators $M(\Sigma), M'(\Sigma')$ with the same excitation configuration differ by a closed strong symmetry on $\rho$. Such an excitation is **breakable** (trivial in $S_{\mathrm{str}}(\rho)$) if there exist local unitaries $u_k$ supported in bounded neighborhoods of each $B_k$ such that $(\prod_k u_k) M(\Sigma)\rho = e^{i\beta}\rho$ (or equivalently on each pure state in the support of $\rho$).
- Modulo breakable excitations, the unbreakable open strong operators define the $\mathbb{Z}\mathcal{T}$-module $S_{\mathrm{str}}(\rho)$ of **strongly deconfined excitations** of $\rho$.
- A **remaining remote detector** of $\rho$ is a closed strong symmetry $D(\Gamma)$ ($D(\Gamma)\rho = e^{i\phi_D}\rho$) supported on a shell/geometry $\Gamma$ at distance $R \gg 1$ from the excitation locus $B_1$ of an open strong operator $M(\Sigma)$. Its remote-detection phase $e^{2\pi i \Theta_{\mathrm{str}}(a, d)}$ is defined by
  $$D(\Gamma) \big(M(\Sigma)\rho M(\Sigma)^\dagger\big) = e^{i(\phi_D + 2\pi \Theta_{\mathrm{str}}(a, d))} \big(M(\Sigma)\rho M(\Sigma)^\dagger\big) \iff M(\Sigma)^\dagger D(\Gamma) M(\Sigma) D(\Gamma)^\dagger \rho = e^{2\pi i \Theta_{\mathrm{str}}(a, d)} \rho.$$
- The **transparent strong submodule** is the left kernel
  $$\mathcal{T}_{\mathrm{str}}(\rho) := \ker_{\mathrm{L}}(\Theta_{\mathrm{str}}) = \{a \in S_{\mathrm{str}}(\rho) : \Theta_{\mathrm{str}}(a, d) = 0 \;\forall d \in D_{\mathrm{str}}(\rho)\}.$$
  A mixed state with a nontrivial **anomalous** element $a^* \in \mathcal{T}_{\mathrm{str}}(\rho)$ (e.g., $\theta_{a^*} \neq +1$) violates pure-state remote detectability while forbidding condensation/breakability of $a^*$.

**Definition 1.1 (Two-Way FDLC Phase Equivalence).** A **finite-depth local quantum channel (FDLC)** $\mathcal{N}$ on a 3D lattice is a completely positive trace-preserving (CPTP) map admitting a Stinespring dilation
$$\mathcal{N}(\rho) = \operatorname{Tr}_E\!\left[V (\rho \otimes |0\rangle\langle 0|_E) V^\dagger\right],$$
where $\mathcal{H}_E = \bigotimes_r \mathcal{H}_{E,r}$ consists of finite-dimensional local ancillas initialized in a product state $|0\rangle_E$ and $V$ is a finite-depth local unitary circuit (FDLUC) with $O(1)$ light-cone radius $R_{\mathcal{N}}$. Two mixed states $\rho_1, \rho_2$ are **two-way FDLC-equivalent** ($\rho_1 \leftrightarrow_{\mathrm{FDLC}} \rho_2$) iff there exist FDLCs $\mathcal{N}, \mathcal{M}$ such that $\mathcal{N}(\rho_1) = \rho_2$ and $\mathcal{M}(\rho_2) = \rho_1$ [14, 16].

**Lemma 1.2 (Stinespring Strong-Symmetry Pullback [14]).** *If $\mathcal{N}(\rho_1) = \rho_2$ via an FDLUC Stinespring dilation $V$ of radius $R_{\mathcal{N}}$, and $W$ is any unitary operator on $\mathcal{H}_2$ obeying $W\rho_2 = e^{i\phi}\rho_2$, then $\widetilde{W} := V^\dagger (W \otimes I_E) V$ satisfies:*
1. $\widetilde{W}(\rho_1 \otimes |0\rangle\langle 0|_E) = e^{i\phi}(\rho_1 \otimes |0\rangle\langle 0|_E)$;
2. $\operatorname{supp}(\widetilde{W}) \subseteq N_{R_{\mathcal{N}}}(\operatorname{supp}(W))$ *(the $R_{\mathcal{N}}$-neighborhood of $\operatorname{supp}(W)$)*;
3. *$W \mapsto \widetilde{W}$ is an exact $^*$-algebra homomorphism preserving all products, commutators, involutory identities ($W^2 = I$), and statistical-process operators.*

*Proof.* Using $\rho_2 = \operatorname{Tr}_E[V(\rho_1 \otimes |0\rangle\langle 0|_E)V^\dagger]$ and cyclicity of the trace:
$$e^{i\phi} = \operatorname{Tr}(W\rho_2) = \operatorname{Tr}\!\left[\widetilde{W}(\rho_1 \otimes |0\rangle\langle 0|_E)\right] = \sum_k p_k \langle\psi_k|\widetilde{W}|\psi_k\rangle,$$
where $\rho_1 \otimes |0\rangle\langle 0|_E = \sum_k p_k |\psi_k\rangle\langle\psi_k|$ ($p_k > 0$, $\sum_k p_k = 1$). Because $\widetilde{W}$ is unitary, $|\langle\psi_k|\widetilde{W}|\psi_k\rangle| \le 1$ for every $k$; equality forces $\langle\psi_k|\widetilde{W}|\psi_k\rangle = e^{i\phi}$ and hence $\widetilde{W}|\psi_k\rangle = e^{i\phi}|\psi_k\rangle$ for every $k$, i.e. $\widetilde{W}(\rho_1 \otimes |0\rangle\langle 0|_E) = e^{i\phi}(\rho_1 \otimes |0\rangle\langle 0|_E)$. Properties (2) and (3) follow immediately from $V$ being a unitary circuit of light-cone radius $R_{\mathcal{N}}$. $\blacksquare$

---

## 2. General Construction: Dual-Framing Decoherence of Emergent Fermionic Fracton Gauge Theories

We now formulate a general lattice construction that takes **any** 3D bosonic spin model obtained by gauging a $\mathbb{Z}_2$ subsystem fermion parity symmetry [5] and produces an exact fixed-point mixed state whose surviving strong excitations are purely the transparent emergent fermionic gauge charges (fractons, lineons, or planons according to the subsystem symmetry).

### 2.1 Polynomial Representation of Bosonized Fermionic Fracton Gauge Theories

Let $R = \mathbb{F}_2[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ with the spatial-inversion involution $\overline{x^i y^j z^k} = x^{-i} y^{-j} z^{-k}$, and write $M^\dagger := (\overline{M})^T$ for matrices over $R$. Consider a 3D cubic lattice $\Lambda = \mathbb{Z}^3$ with $m$ qubits per unit cell, labeled by $\sigma = (\alpha, \lambda) \in \{1, \dots, m\} \times \Lambda$.

Following Shirley [5], gauging a $\mathbb{Z}_2$ subsystem fermion parity symmetry on a trivial fermionic insulator (one complex fermion per site $\lambda$ with Majorana operators $\gamma_\lambda, \gamma'_\lambda$) starts from $m$ local even-body minimal couplings $c_{\alpha,\lambda} = \prod_{\mu \in \lambda f_\alpha} \gamma_\mu$, where each $f_\alpha \in R$ has **even** Hamming weight $|f_\alpha| \equiv 0 \pmod{2}$. The boundary map $\partial = (f_1, \dots, f_m): R^m \to R$ encodes the Gauss-law charge stabilizers
$$A_\lambda = \prod_{\alpha=1}^{m} \prod_{\mu \in \lambda \overline{f}_\alpha} X_{\alpha,\mu} \quad \longleftrightarrow \quad \lambda \cdot (\overline{f}_1, \dots, \overline{f}_m \mid 0, \dots, 0),$$
so a single Pauli $Z_{\alpha,\lambda}$ anticommutes with $A_\mu$ iff $\mu \in \lambda f_\alpha$. Because $c_{\alpha,\lambda}$ and $c_{\beta,\mu}$ anticommute iff $|\lambda f_\alpha \cap \mu f_\beta| \equiv 1 \pmod 2$, the Majorana anticommutation matrix in Laurent polynomial form is the $m \times m$ Hermitian matrix
$$\mathcal{K} := \partial^\dagger \partial = \big(f_\alpha \overline{f}_\beta\big)_{1 \le \alpha,\beta \le m} \in M_m(R), \qquad \mathcal{K}^\dagger = \mathcal{K}.$$
Every diagonal entry $\mathcal{K}_{\alpha\alpha} = f_\alpha \overline{f}_\alpha$ has **zero constant term** over $\mathbb{F}_2$ because $|f_\alpha|$ is even. Consequently, $\mathcal{K}$ always admits a **framing splitting** $M \in M_m(R)$ satisfying
$$M + M^\dagger = \mathcal{K} = \partial^\dagger \partial \pmod{2}, \qquad [1](M_{\alpha\alpha}) = 0 \quad (\forall \alpha = 1,\dots,m). \tag{2.1}$$

Given any framing matrix $M$ satisfying (2.1), define the **forward-framing** fermionic hopping operators $L_{\alpha,\lambda}$ and the **opposite-framing (dual)** hopping operators $\tilde{L}_{\alpha,\lambda}$ as canonical Hermitian Pauli operators (with $P = +\prod X \prod Y \prod Z = i^{|x\cap z|} X^x Z^z$):
$$L_{\alpha,\lambda} := Z_{\alpha,\lambda} \prod_{\beta=1}^{m} \prod_{\mu \in \lambda M_{\alpha\beta}} X_{\beta,\mu}, \qquad \tilde{L}_{\alpha,\lambda} := Z_{\alpha,\lambda} \prod_{\beta=1}^{m} \prod_{\mu \in \lambda (M^\dagger)_{\alpha\beta}} X_{\beta,\mu}. \tag{2.2}$$
Because $[1](M_{\alpha\alpha}) = [1](\overline{M_{\alpha\alpha}}) = 0$, the $X$-support and $Z$-support of $L_{\alpha,\lambda}$ (and of $\tilde{L}_{\alpha,\lambda}$) are strictly disjoint, so both operators are pure tensor products of $X$'s and a single $Z$:
$$L_{\alpha,\lambda}^\dagger = L_{\alpha,\lambda}, \qquad L_{\alpha,\lambda}^2 = +I, \qquad \tilde{L}_{\alpha,\lambda}^\dagger = \tilde{L}_{\alpha,\lambda}, \qquad \tilde{L}_{\alpha,\lambda}^2 = +I.$$
For any flux relation $\beta = (\beta_1, \dots, \beta_m) \in \ker(\partial) \subset R^m$ (so $\sum_\alpha f_\alpha \beta_\alpha = 0$ in $R$), the bosonized flux stabilizer is the canonical Hermitian product
$$\tilde{B}_\lambda^{(\beta)} := \eta_\beta \prod_{\alpha=1}^{m} \prod_{\mu \in \lambda \beta_\alpha} L_{\alpha,\mu}, \tag{2.3}$$
with phase $\eta_\beta \in \{\pm 1, \pm i\}$ fixed by the canonical $\{I,X,Y,Z\}$ sign (which gives exact global consistency on $T^3$; see Section 3). The parent bosonic Hamiltonian is
$$H_0 = -\sum_{\lambda \in \Lambda} A_\lambda - \sum_{\lambda \in \Lambda} \sum_{s} \tilde{B}_\lambda^{(s)}, \tag{2.4}$$
where $\{\beta^{(s)}\}$ generates $\ker(\partial)$.

**Lemma 2.1 (Canonical Independence of the Framing Splitting).** *If $M, M' \in M_m(R)$ both satisfy (2.1), then $S := M' + M \in M_m(R)$ is Hermitian ($S^\dagger = S$) with zero constant diagonal terms, and the finite-depth local Clifford circuit $U_S = \prod_{\{\sigma,\tau\} : S_{\sigma,\tau} = 1} (H_\sigma H_\tau \mathrm{CZ}_{\sigma,\tau} H_\sigma H_\tau)$ satisfies $U_S X_\sigma U_S^\dagger = X_\sigma$, $U_S L_\sigma U_S^\dagger = L'_\sigma$, $U_S A_\lambda U_S^\dagger = A_\lambda$, and $U_S \tilde{B}_\lambda^{(s)} U_S^\dagger = \pm \tilde{B}_\lambda^{\prime (s)}$. Thus all valid framings yield local-unitarily equivalent parent Hamiltonians.*

*Proof.* Every two-qubit gate $H_\sigma H_\tau \mathrm{CZ}_{\sigma,\tau} H_\sigma H_\tau = \exp\!\big(i\frac{\pi}{4}(I-X_\sigma)(I-X_\tau)\big)$ is diagonal in the $X$-basis, so all gates mutually commute (depth $\le O(1)$), leave every $X_\sigma$ invariant, and conjugate $Z_\sigma \mapsto Z_\sigma \prod_{\tau : S_{\sigma,\tau}=1} X_\tau$. $\blacksquare$

### 2.2 The Dual-Framing Local Decoherence Channel $\mathcal{E}_p$

Define the single-site local Pauli dephasing channel at site $\sigma = (\alpha,\lambda)$ with noise strength $p \in [0, 1]$:
$$\mathcal{E}_{\sigma,p}(\rho) := (1-p)\rho + p \tilde{L}_\sigma \rho \tilde{L}_\sigma^\dagger, \qquad \mathcal{E}_p := \bigcirc_{\sigma} \mathcal{E}_{\sigma,p}. \tag{2.5}$$

**Theorem 2.2 (Exact Structure of the Dual-Framing Decohered State).** *For any framing matrix $M$ satisfying (2.1) with maximum $L_\infty$ hopping range $r_0 = \max\{\|\mathbf{v}\|_\infty : \mathbf{v} \in M_{\alpha\beta}\}$:*
1. **Exact forward–dual commutation:** For all $\sigma = (\alpha,\lambda)$ and $\tau = (\beta,\mu)$,
   $$[L_\sigma, \tilde{L}_\tau] = 0, \qquad [\tilde{B}_\lambda^{(s)}, \tilde{L}_\tau] = 0, \qquad [L_\sigma, \tilde{B}_\lambda^{(s)}] = 0, \qquad \langle X_\sigma, \tilde{L}_\tau \rangle_{\mathrm{symp}} = \delta_{\sigma,\tau}. \tag{2.6}$$
2. **Exact channel commutativity and finite depth:** Every pair of elementary channels commutes identically ($[\mathcal{E}_{\sigma,p}, \mathcal{E}_{\tau,p}] = 0$ for all $\sigma, \tau$ and all $p \in [0, 1]$), so $\mathcal{E}_p$ is order-independent and realizes a translation-invariant **finite-depth local quantum channel** of exact circuit depth $D_{\mathcal{E}} \le m(2 r_0 + 1)^3$.
3. **Exact preservation of strong $L$-symmetries and windmill invariants for all $p \in [0, 1]$:** Every closed $L$-operator $W_L = \prod_{\sigma \in \gamma} L_\sigma$ ($\partial \gamma = 0$) and every windmill operator $U_\theta$ built from $\{L_\sigma\}$ commutes with every Kraus operator $\tilde{L}_\tau$. Hence for any parent ground state $\rho_0 = |\Psi_0\rangle\langle\Psi_0|$ (with $W_L \rho_0 = \lambda_L \rho_0$ and $U_\theta \rho_0 = \theta \rho_0$),
   $$\tilde{B}_\lambda^{(s)} \mathcal{E}_p(\rho_0) = \mathcal{E}_p(\rho_0), \qquad W_L \mathcal{E}_p(\rho_0) = \lambda_L \mathcal{E}_p(\rho_0), \qquad U_\theta \mathcal{E}_p(\rho_0) = \theta \mathcal{E}_p(\rho_0) \qquad \forall p \in [0, 1]. \tag{2.7}$$
4. **Exact decay of conjugate weak symmetries:** Every pure-$X$ closed operator $W_A(\Omega) = \prod_{\lambda \in \Omega} A_\lambda$ obeys $W_A(\Omega) \mathcal{E}_p(\rho_0) W_A(\Omega)^\dagger = \mathcal{E}_p(\rho_0)$ (weak symmetry) and
   $$\operatorname{Tr}\!\left[W_A(\Omega)\, \mathcal{E}_p(\rho_0)\right] = (1 - 2p)^{|\operatorname{supp}(W_A(\Omega))|}. \tag{2.8}$$
5. **Exact fixed-point density matrix at $p = 1/2$:** Let $\mathcal{G}_{\mathrm{noise}} = \langle \tilde{L}_\sigma \rangle$. On any finite periodic 3-torus $T^3$ with $N = m L_x L_y L_z$ qubits (or on $\mathbb{R}^3$), $\operatorname{rank}_{\mathbb{F}_2}(\mathcal{G}_{\mathrm{noise}}) = N$ and the exact Pauli commutant of $\mathcal{G}_{\mathrm{noise}}$ is $\mathcal{C}(\mathcal{G}_{\mathrm{noise}}) = \langle L_\sigma \rangle$. No nontrivial product of $A_\lambda$'s commutes with all $\tilde{L}_\sigma$. Consequently, the maximally decohered state $\rho = \mathcal{E}_{1/2}(\rho_0)$ is the exact stabilizer mixed state
   $$\rho = \frac{1}{d_{\mathcal{C}}} \Pi_{\mathcal{S}_{\mathrm{str}}}, \qquad \mathcal{S}_{\mathrm{str}} = \langle \tilde{B}_\lambda^{(s)}, \; \mathcal{S}_T \rangle, \tag{2.9}$$
   where $\mathcal{S}_T$ is the abelian group of non-contractible strong $L$-logicals of $\rho_0$ on $T^3$ (absent on $\mathbb{R}^3$). For the chosen parent eigenstate of all closed forward moves, all elements of $\mathcal{S}_T$ mutually commute and commute with every $L_\sigma$, so $\rho$ retains $k_{\mathrm{cl}} = \operatorname{rank}_{\mathbb{F}_2}(\mathcal{S}_T / \langle \tilde{B}_\lambda^{(s)} \rangle)$ classical logical bits and **zero** quantum coherent logical qubits ($k_q = 0$).

*Proof.*
(1) The symplectic inner product of $L_{\alpha,0} = (M_{\alpha,1},\dots,M_{\alpha,m} \mid e_\alpha)$ and $\tilde{L}_{\beta,\mu} = \mu \cdot ((M^\dagger)_{\beta,1},\dots,(M^\dagger)_{\beta,m} \mid e_\beta)$ is the coefficient of $\mu$ in
$$M_{\alpha\beta} + \overline{(M^\dagger)_{\beta\alpha}} = M_{\alpha\beta} + M_{\alpha\beta} \equiv 0 \pmod{2},$$
so $[L_\sigma, \tilde{L}_\tau] = 0$ identically. Since $\tilde{B}_\lambda^{(s)}$ is a product of $L_\sigma$'s, $[\tilde{B}_\lambda^{(s)}, \tilde{L}_\tau] = 0$. Furthermore, for any closed $L$-operator $W_L = \prod_\sigma L_\sigma^{b_\sigma}$ with $\partial b = 0$,
$$\langle W_L, L_\tau \rangle_{\mathrm{symp}} = \sum_\sigma b_\sigma \langle L_\sigma, L_\tau \rangle_{\mathrm{symp}} = \sum_\sigma b_\sigma (\partial^\dagger \partial)_{\sigma,\tau} = \sum_\lambda (\partial b)_\lambda \overline{f}_{\tau,\lambda} = 0 \pmod{2},$$
so $[W_L, L_\tau] = 0$ for every $\tau$; in particular $[L_\sigma, \tilde{B}_\lambda^{(s)}] = 0$. Since $\tilde{L}_\tau$ has $Z$-support solely on $\tau$, $\langle X_\sigma, \tilde{L}_\tau \rangle_{\mathrm{symp}} = \delta_{\sigma,\tau}$.

(2) Because $\tilde{L}_\sigma$ and $\tilde{L}_\tau$ are Pauli operators, $\tilde{L}_\sigma \tilde{L}_\tau = \pm \tilde{L}_\tau \tilde{L}_\sigma$, so $\tilde{L}_\sigma \tilde{L}_\tau \rho \tilde{L}_\tau^\dagger \tilde{L}_\sigma^\dagger = (\pm 1)^2 \tilde{L}_\tau \tilde{L}_\sigma \rho \tilde{L}_\sigma^\dagger \tilde{L}_\tau^\dagger$, giving $[\mathcal{E}_{\sigma,p}, \mathcal{E}_{\tau,p}] = 0$. Two sites $\lambda, \lambda'$ with $\|\lambda - \lambda'\|_\infty \ge 2 r_0 + 1$ have disjoint supports for $\tilde{L}_{\alpha,\lambda}$ and $\tilde{L}_{\alpha,\lambda'}$, so partitioning $\Lambda \times \{1,\dots,m\}$ by $(\lambda \bmod (2r_0+1), \alpha)$ realizes $\mathcal{E}_p$ in $m(2r_0+1)^3$ layers of strictly non-overlapping local CPTP maps.

(3) Immediate from (1), since $\mathcal{E}_p(O \rho_0) = O \mathcal{E}_p(\rho_0)$ for any $O$ commuting with all $\tilde{L}_\tau$.

(4) Each single-site channel maps a Pauli $P$ to $P$ if $[P, \tilde{L}_\sigma] = 0$ and to $(1-2p)P$ if $\{P, \tilde{L}_\sigma\} = 0$. Because $W_A(\Omega)$ is pure $X$-type and $\langle X_\sigma, \tilde{L}_\tau \rangle_{\mathrm{symp}} = \delta_{\sigma,\tau}$, exactly $|\operatorname{supp}(W_A(\Omega))|$ noise generators anticommute with $W_A(\Omega)$, yielding (2.8) and weak invariance $W_A \mathcal{E}_p(\rho_0) W_A^\dagger = \mathcal{E}_p(\rho_0)$.

(5) The $Z$-parts of $\{\tilde{L}_\sigma\}$ are the $N$ standard basis vectors $\{e_\sigma\}$, so $\operatorname{rank}_{\mathbb{F}_2}(\mathcal{G}_{\mathrm{noise}}) = N$ and likewise $\operatorname{rank}_{\mathbb{F}_2}(\langle L_\sigma \rangle) = N$. Since $[L_\sigma, \tilde{L}_\tau] = 0$ and $\dim_{\mathbb{F}_2}(\mathcal{P}_N / \{\pm 1, \pm i\}) = 2N$, we obtain $\mathcal{C}(\mathcal{G}_{\mathrm{noise}}) = \langle L_\sigma \rangle$ exactly. A pure-$X$ operator $P = \prod_\sigma X_\sigma^{a_\sigma}$ commutes with all $\tilde{L}_\tau$ iff $a_\tau = 0$ for all $\tau$, i.e. $P = I$. Thus at $p = 1/2$, expanding $\rho_0 = 2^{-N}\sum_{g \in \mathcal{S}_0} g$ retains precisely $\mathcal{S}_{\mathrm{str}} = \mathcal{S}_0 \cap \mathcal{C}(\mathcal{G}_{\mathrm{noise}}) = \mathcal{S}_0 \cap \langle L_\sigma \rangle$. Every element of $\mathcal{S}_0 \cap \langle L_\sigma \rangle$ commutes with all $A_\lambda$, hence is a closed $L$-operator ($\partial b = 0$), and by the proof of (1) all closed $L$-operators pairwise commute with each other and with every $L_\sigma$. Therefore no non-commuting logical pair exists in $\mathcal{C}(\mathcal{S}_{\mathrm{str}}) \cap \mathcal{C}(\mathcal{G}_{\mathrm{noise}})$, giving $k_q = 0$. $\blacksquare$

---

## 3. Explicit 3D Bosonic Lattice Realizations

### 3.1 Primary Model (Type-II Fractal IMFO): Decohered Twisted Haah's Code $\rho_{\mathrm{Haah}}^F$

We take two qubits per vertex ($m = 2$, $\alpha \in \{1, 2\}$) on the 3D cubic lattice $\Lambda = \mathbb{Z}^3$, with the Haah cubic code boundary polynomials [10, 11, 4]:
$$f_1 = 1 + x + y + z, \qquad f_2 = 1 + xy + yz + zx,$$
and the framing polynomials of Song–Tantivasadakarn–Shirley–Hermele [4]:
$$t_1 = x + y + z + \overline{x}y + \overline{y}z + \overline{z}x, \qquad t_2 = xy + yz + zx + \overline{x}y + \overline{y}z + \overline{z}x.$$
Direct expansion over $\mathbb{F}_2$ verifies $t_1 + \overline{t}_1 = f_1 \overline{f}_1$ and $t_2 + \overline{t}_2 = f_2 \overline{f}_2$, with $[1](t_1) = [1](t_2) = 0$. We choose the exact framing matrix
$$M_H = \begin{pmatrix} t_1 & f_1 \overline{f}_2 \\ 0 & \overline{t}_2 \end{pmatrix}, \qquad M_H^\dagger = \begin{pmatrix} \overline{t}_1 & 0 \\ f_2 \overline{f}_1 & t_2 \end{pmatrix}. \tag{3.1}$$
Because $M_H + M_H^\dagger = \begin{pmatrix} f_1\overline{f}_1 & f_1\overline{f}_2 \\ f_2\overline{f}_1 & f_2\overline{f}_2 \end{pmatrix} = \partial^\dagger \partial$ and $(f_2, f_1) M_H = \big(t_1 f_2,\; f_1(f_2 \overline{f}_2 + \overline{t}_2)\big) = (t_1 f_2,\; t_2 f_1)$, the parent Pauli stabilizer Hamiltonian $H_{\mathrm{Haah}}^F = -\sum_\lambda (A_\lambda + \tilde{B}_\lambda)$ has generators
$$A_\lambda = \lambda \cdot \big(\overline{f}_1,\; \overline{f}_2 \;\big|\; 0,\; 0\big), \qquad \tilde{B}_\lambda = \lambda \cdot \big(t_1 f_2,\; t_2 f_1 \;\big|\; f_2,\; f_1\big), \tag{3.2}$$
reproducing the twisted Haah's code of Refs. [5, 4].

**Canonical sign fix on $T^3$.** For $\tilde{B}_0$, the overlap between the $X$-support $(t_1 f_2, t_2 f_1)$ and the $Z$-support $(f_2, f_1)$ has cardinality $3 + 3 = 6 \equiv 2 \pmod{4}$ (specifically, $Y$ on $\alpha=1$ at $yz, zx, xy$ and on $\alpha=2$ at $x, y, z$, together with $38$ $X$'s and $2$ $Z$'s, total weight $46$). Writing $\tilde{B}_\lambda$ with the canonical all-plus single-qubit Pauli sign
$$\tilde{B}_\lambda = + \prod_{q \in X\setminus Z} X_q \prod_{q \in X\cap Z} Y_q \prod_{q \in Z\setminus X} Z_q = i^{6} X^{x(\tilde{B}_\lambda)} Z^{z(\tilde{B}_\lambda)} = - X^{x(\tilde{B}_\lambda)} Z^{z(\tilde{B}_\lambda)}$$
gives the sign convention checked on the finite tori in Suite 2. For the theorem at arbitrary sizes, take a simultaneous eigenstate and its consistent local signs as in §4.5. A uniform all-plus sign statement on every torus is unnecessary. The Hamiltonian displayed above uses the corresponding signed local terms. The signs of the cleaners are chosen to stabilize the target.

The forward and dual hopping operators $L_{\alpha,\lambda}, \tilde{L}_{\alpha,\lambda}$ defined by (2.2) and (3.1) have weights $17$ ($\alpha=1$) and $7$ ($\alpha=2$) and $L_\infty$ radius $r_0 = 1$, so the local decoherence channel $\mathcal{E}_p = \bigcirc_{\lambda,\alpha} \mathcal{E}_{\lambda,\alpha;p}$ has exact finite depth $D_{\mathcal{E}} \le 2 \times 3^3 = 54$. At $p = 1/2$, Theorem 2.2 gives the fixed-point mixed state $\rho_{\mathrm{Haah}}^F = \frac{1}{d_{\mathcal{C}}} \Pi_{\mathcal{S}_{\mathrm{str}}}$ with $\mathcal{S}_{\mathrm{str}} = \langle \tilde{B}_\lambda, \mathcal{S}_T \rangle$.

We now establish the three algebraic pillars of $\rho_{\mathrm{Haah}}^F$:

**Proposition 3.1 (Self-Contained Proof of Haah's No-Strings Theorem for $R/I$ and $R/\overline{I}$ [10, 11]).** *Let $I = (f_1, f_2) \subset R = \mathbb{F}_2[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$. Then $R/I$ is an integral domain, and there exists no nonzero element $[a] \in R/I$ (nor in $R/\overline{I}$) and no nonzero translation $\mathbf{t} = (t_x, t_y, t_z) \in \mathbb{Z}^3 \setminus \{(0,0,0)\}$ such that $(1 + x^{t_x} y^{t_y} z^{t_z}) a \in I$. Consequently, $S_{\mathrm{str}}(\rho_{\mathrm{Haah}}^F) \cong R/I$ (and the parent pure module $(R/I) \times (R/\overline{I})$) contains zero mobile particles, zero planons, and zero lineons.*

*Proof.* Eliminating $z = 1 + x + y$ via $f_1 = 0$ yields $R/(f_1) \cong \mathbb{F}_2[x^{\pm 1}, y^{\pm 1}, (1+x+y)^{-1}]$, under which $f_2$ maps to
$$\bar{f}_2(x, y) := 1 + xy + (x+y)(1+x+y) = y^2 + (1+x)y + (1+x+x^2) \in \mathbb{F}_2[x, y].$$
If $\bar{f}_2$ factored in $\mathbb{F}_2[x,y]$ as $(y + p(x))(y + q(x))$, evaluating at $x = 0$ would require $p(0) + q(0) = 1$ and $p(0)q(0) = 1$ in $\mathbb{F}_2$, which is impossible. Moreover, $\bar{f}_2(0, y) = 1+y+y^2$, $\bar{f}_2(x, 0) = 1+x+x^2$, and $\bar{f}_2(x, 1+x) = 1+x+x^2$ are all nonzero, so $\bar{f}_2$ is not divisible by $x$, $y$, or $1+x+y$. Thus $(\bar{f}_2)$ is a prime ideal in the localization $R/(f_1)$, so $R/I$ is an **integral domain**.

Suppose $(1 + x^{t_x} y^{t_y} z^{t_z}) a = 0$ in $R/I$ with $[a] \neq 0$. Because $R/I$ is an integral domain, this forces $x^{t_x} y^{t_y} z^{t_z} = 1$ in $R/I$. Let $\mathbb{F}_4 = \mathbb{F}_2(\omega)$ with $\omega^2 = \omega + 1$ ($\omega^3 = 1$). Over $\mathbb{F}_4[x, y]$, $\bar{f}_2$ factors as $(x + \omega y + \omega^2)(x + \omega^2 y + \omega)$. Parametrizing the first linear factor in the rational function field $\mathbb{F}_4(t)$ defines a ring homomorphism $\varphi: R/I \to \mathbb{F}_4(t)$ via
$$\varphi(x) = t, \qquad \varphi(y) = \omega^2(t + \omega^2) = \omega + \omega^2 t, \qquad \varphi(z) = \omega(t + \omega) = \omega^2 + \omega t.$$
Direct substitution verifies $\varphi(f_1) = 1 + t + (\omega + \omega^2 t) + (\omega^2 + \omega t) = 0$ and $\varphi(x) + \omega \varphi(y) + \omega^2 = t + (t + \omega^2) + \omega^2 = 0 \implies \varphi(f_2) = 0$. Applying $\varphi$ to $x^{t_x} y^{t_y} z^{t_z} = 1$ gives
$$\omega^{2 t_y + t_z} \, t^{t_x} \, (t + \omega^2)^{t_y} \, (t + \omega)^{t_z} = 1 \quad \text{in } \mathbb{F}_4(t).$$
Since $t$, $t + \omega^2$, and $t + \omega$ are three pairwise distinct irreducible linear polynomials in the UFD $\mathbb{F}_4[t]$ (having distinct roots $0, \omega^2, \omega \in \mathbb{F}_4$), unique factorization forces $t_x = t_y = t_z = 0$. Applying the spatial inversion involution $x \mapsto \overline{x}, y \mapsto \overline{y}, z \mapsto \overline{z}$ proves the identical statement for $R/\overline{I}$. $\blacksquare$

**Proposition 3.2 (Exactness of $\ker\partial_A = \operatorname{im}\partial_B$).** *In the UFD $R = \mathbb{F}_2[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$, $\gcd(f_1, f_2) = 1$. Therefore $f_1 b_1 + f_2 b_2 = 0$ in $R$ if and only if $(b_1, b_2) = (f_2 q, f_1 q)$ for a unique $q \in R$; equivalently, every finitely supported closed $L$-operator on $\mathbb{R}^3$ is a product of local $\tilde{B}_\lambda$ stabilizers.*

*Proof.* $f_1 = (1+x+y) + z$ is linear in $z$ with coprime coefficients, hence irreducible in $R$. Since $f_2|_{z=1+x+y} = \bar{f}_2 \neq 0$, $f_1 \nmid f_2$, so $\gcd(f_1, f_2) = 1$. Unique factorization in $R$ then yields $f_1 b_1 = f_2 b_2 \iff \exists! q \in R$ with $b_1 = f_2 q$ and $b_2 = f_1 q$. $\blacksquare$

**Proposition 3.3 (Multi-Plane Fermionic Fractal Windmill Self-Statistics and Origin-Cleaning).** *In $\rho_{\mathrm{Haah}}^F$, the elementary surviving fracton $a^* = [1] \in R/I$ admits fractal windmill self-exchange processes in all three coordinate planes ($yz$, $zx$, $xy$). Explicitly, in the $yz$-plane let $g = (y+z)f_1 + f_2 = 1 + y + y^2 + z + yz + z^2$. For any scale $l = 2^n$ ($n \ge 1$), define the three canonical Hermitian Pauli operators*
$$M_1 := \mathcal{L}\big(g^{l-1}(y+z),\; g^{l-1}\big), \qquad M_2 := \mathcal{L}\big(y^{-2l} g^{l-1}(y+z),\; y^{-2l} g^{l-1}\big), \qquad M_3 := \mathcal{L}\big(z^{-2l} g^{l-1}(y+z),\; z^{-2l} g^{l-1}\big), \tag{3.3}$$
*where $\mathcal{L}(b_1, b_2)$ denotes the canonical Hermitian Pauli product of $L_{1,\lambda}$ ($\lambda \in b_1$) and $L_{2,\lambda}$ ($\lambda \in b_2$). Then:*
1. *$M_1, M_2, M_3$ are supported inside the three 2D mobility cones $K_1 = \mathrm{cone}(\hat{y}, \hat{z})$, $K_2 = \mathrm{cone}(-\hat{y}, \hat{z}-\hat{y})$, $K_3 = \mathrm{cone}(-\hat{z}, \hat{y}-\hat{z})$ (thickened by $r_0 = 1$), satisfy $M_i^2 = +I$, and create $A$-syndromes $\{c_0\} \cup \eta_i$ sharing only the origin $c_0 = (0,0,0)$, with the far-away tip sets $\eta_1, \eta_2, \eta_3$ pairwise disjoint and at $L_\infty$-distance $\ge l$ from $c_0$ and from each other.*
2. *$M_1, M_2, M_3$ pairwise anticommute ($\{M_i, M_j\} = 0$ for $i \neq j$), so the six-step windmill operator satisfies*
   $$U_\theta := M_3^\dagger M_2 M_1^\dagger M_3 M_2^\dagger M_1 = -I \implies U_\theta \, \mathcal{E}_p(\rho_0) = - \mathcal{E}_p(\rho_0) \qquad \forall p \in [0, 1]. \tag{3.4}$$
   *Cyclic permutation $(x,y,z) \to (y,z,x) \to (z,x,y)$ gives identical fermionic windmills $\theta_{a^*}^{(yz)} = \theta_{a^*}^{(zx)} = \theta_{a^*}^{(xy)} = -1$ for the exact same fracton $a^*$.*
3. *(Origin-cleaning strong symmetries) For every cleaning radius $r$ with $l$ sufficiently large depending on $r$, there exist finite products $S_{32}, S_{13}, S_{21} \in \mathcal{S}_{\mathrm{str}} = \langle \tilde{B}_\lambda \rangle$ such that the operators $N_{ij} := S_{ij} M_i^\dagger M_j$ have **zero** Pauli support (both $X$ and $Z$) inside the ball $B_r(c_0) = [-r, r]^3$, and satisfy*
   $$N_{32} N_{13} N_{21} = - S_{32} S_{13} S_{21}, \qquad \big(N_{32} N_{13} N_{21}\big) \rho_{\mathrm{Haah}}^F = -\rho_{\mathrm{Haah}}^F. \tag{3.5}$$

*Proof.*
(1) Using $\partial(y+z, 1) = (y+z)f_1 + f_2 = g$ and characteristic $2$, $\partial\big(g^{l-1}(y+z), g^{l-1}\big) = g^{2^n} = 1 + y^l + y^{2l} + z^l + y^l z^l + z^{2l}$, which contains $c_0 = (0,0,0)$ and five tips $\eta_1$ at $L_\infty$-distance $\ge l$ in $K_1$. Shifting by $y^{-2l}$ and $z^{-2l}$ keeps $c_0$ fixed (as $y^{-2l} \cdot y^{2l} = 1$ and $z^{-2l} \cdot z^{2l} = 1$) while placing $\eta_2 \subset K_2$ and $\eta_3 \subset K_3$ at pairwise disjoint sites of distance $\ge l$.
(2) Because $L_{\alpha,\lambda}$ reproduces the exact Majorana anticommutation algebra $\langle L_\sigma, L_\tau \rangle_{\mathrm{symp}} = (\partial^\dagger \partial)_{\sigma,\tau}$, the symplectic inner product of any two $L$-operators $M_i, M_j$ equals the parity of the intersection of their $A$-syndromes:
$$\langle M_i, M_j \rangle_{\mathrm{symp}} = \big|(\{c_0\} \cup \eta_i) \cap (\{c_0\} \cup \eta_j)\big| \bmod 2 = |\{c_0\}| \bmod 2 = 1 \qquad (i \neq j).$$
Hence $M_i M_j = - M_j M_i$ for all $i \neq j$, and $M_3^\dagger M_2 M_1^\dagger M_3 M_2^\dagger M_1 = (-1)^3 M_3^\dagger M_3 M_2 M_2^\dagger M_1^\dagger M_1 = -I$.
(3) Because $M_i^\dagger M_j$ is an $L$-operator whose $A$-syndrome $\eta_i \cup \eta_j$ vanishes identically inside the ball $B_{l-1}(c_0)$, local exactness of the Koszul complex $\ker\partial_A = \operatorname{im}\partial_B$ (Proposition 3.2 and Haah [11]) yields a finite product $S_{ij} = \prod_{\lambda \in Q_{ij}} \tilde{B}_\lambda \in \mathcal{S}_{\mathrm{str}}$ that cancels the $Z$-support of $M_i^\dagger M_j$ on $[-r-1, r+1]^3$; since $r_0 = 1$, every remaining $L_\sigma$ factor lies outside $[-r-1, r+1]^3$, so its full Pauli ($X$ and $Z$) support lies strictly outside $B_r(c_0)$. Because every $\tilde{B}_\lambda$ commutes with every $L_\sigma$ (Theorem 2.2), $S_{ij}$ commutes with all $M_k$ and $S_{kl}$, giving $N_{32} N_{13} N_{21} = S_{32} S_{13} S_{21} U_\theta = - S_{32} S_{13} S_{21}$. For clarity, the local use of exactness has a dual certificate. Fix the finite enlarged box and project the range of $B=(f_2,f_1)^t$ onto it. Every linear functional annihilating that range extends by zero to a finite vector $u$ satisfying $B^\dagger u=0$. Coprimality of the reversed polynomials gives $u=\partial^\dagger v$ for some finite $v$. Choose such a $v$ for each of finitely many basis tests. Once the tips avoid all these supports, every test vanishes on the move-pair coefficients by pairing with their syndrome. Finite-dimensional duality puts the restricted coefficients in the projected range, which proves cleaning without any linear bound on the required move scale. Explicit solutions $S_{32}, S_{13}, S_{21}$ (46, 64, and 64 $\tilde{B}_\lambda$ factors for $l=4, r=2$) are verified in `verify_all.py`. $\blacksquare$

### 3.2 Complementary Model (Type-I Foliated IMFO): Decohered Fermionic X-Cube $\rho_{\mathrm{fXC}}$

To show that our construction is not restricted to Type-II fractal models, we also instantiate Theorem 2.2 for the 3-foliated **fermionic X-cube model** $H_{\mathrm{fXC}}$ [5], defined on a 3D cubic lattice with $m = 3$ edge qubits per unit cell ($\mu \in \{x, y, z\}$), cube boundary polynomials
$$f_x = (1+\overline{y})(1+\overline{z}), \qquad f_y = (1+\overline{z})(1+\overline{x}), \qquad f_z = (1+\overline{x})(1+\overline{y}),$$
and upper-triangular framing matrix ($r_0 = 1$, $t_x = y(z+\overline{z})$, $t_y = z(x+\overline{x})$, $t_z = x(y+\overline{y})$):
$$M_X = \begin{pmatrix} t_x & f_x \overline{f}_y & f_x \overline{f}_z \\ 0 & t_y & f_y \overline{f}_z \\ 0 & 0 & t_z \end{pmatrix}. \tag{3.6}$$
Here $M_X + M_X^\dagger = \partial^\dagger \partial$, and the bosonized vertex stabilizers $\tilde{B}_v^x, \tilde{B}_v^y, \tilde{B}_v^z$ constructed via (2.3) have **zero $Y$-factors** (weights $12, 20, 12$), satisfy $\tilde{B}_v^x \tilde{B}_v^y \tilde{B}_v^z = +I$ identically, and define a consistent commuting Pauli stabilizer Hamiltonian $H_{\mathrm{fXC}} = -\sum_c A_c - \sum_v (\tilde{B}_v^x + \tilde{B}_v^y + \tilde{B}_v^z)$ with $-I \notin \mathcal{S}_0$ on all $T^3$ and exact parent GSD $2^{2L_x + 2L_y + 2L_z - 3}$. Remarkably, by Shirley [5] (and Lemma 2.1), $H_{\mathrm{fXC}}$ is **local-unitarily equivalent** to the ordinary bosonic X-cube model $H_{\mathrm{XC}}$ [8], so the composition of that finite-depth Clifford circuit with our dual-framing channel $\mathcal{E}_{1/2}$ (exact depth $\le 3 \times 3^3 = 81$) prepares $\rho_{\mathrm{fXC}}$ by an FDLC starting directly from the ordinary X-cube ground state!

At $p = 1/2$, Theorem 2.2 yields $\rho_{\mathrm{fXC}} = \frac{1}{d_{\mathcal{C}}} \Pi_{\mathcal{S}_{\mathrm{str}}}$ with:
- **Surviving strong module:** $S_{\mathrm{str}}(\rho_{\mathrm{fXC}}) \cong R / \big((1+\overline{x})(1+\overline{y}), (1+\overline{y})(1+\overline{z}), (1+\overline{z})(1+\overline{x})\big)$, with exact classical memory $k_{\mathrm{cl}} = 2L_x + 2L_y + 2L_z - 3$ and $k_q = 0$ on every $L_x \times L_y \times L_z$ torus.
- **Transparent fermionic foliated fractons:** All four tetrahedral fracton windmills [4] evaluate to $\theta_f^{[xyz]} = \theta_f^{[x\overline{yz}]} = \theta_f^{[\overline{x}y\overline{z}]} = \theta_f^{[\overline{xy}z]} = -1$ (satisfying $\prod_\tau \theta_f^{[\tau]} = +1$ and trivial dipole braiding $S_{ff}^\mu = (-1)(-1) = +1$), with exact origin-cleaning identities $N_{32} N_{13} N_{21} = - S_{32} S_{13} S_{21}$.
- **Strict bosonicity of every surviving planon:** For any excitation $a = \sum_c n_c f(c) \in S_{\mathrm{str}}(\rho_{\mathrm{fXC}})$, the planar parities $Q_{yz}(x) = \sum_{y,z} n_{x,y,z}$, $Q_{zx}(y) = \sum_{x,z} n_{x,y,z}$, $Q_{xy}(z) = \sum_{x,y} n_{x,y,z} \pmod 2$ satisfy $\sum_x Q_{yz}(x) = \sum_y Q_{zx}(y) = \sum_z Q_{xy}(z) = \sum_c n_c \pmod 2$. Any $xy$-planon obeys $t_x a = a$ and $t_y a = a$, forcing $Q_{yz}(x) = Q_{zx}(y) = 0$ (by finite support) and hence **even** total fermion number $\sum_c n_c \equiv 0 \pmod 2$. Likewise for $yz$- and $zx$-planons (and every 1D-mobile excitation decomposes into planons). Thus **every** planon in $S_{\mathrm{str}}(\rho_{\mathrm{fXC}})$ is strictly bosonic ($\theta(d_\mu) = +1$, explicitly verified for all three dipole orientations in `verify_all.py`), and only immobile fractons (odd $\sum_c n_c$) carry fermionic self-statistics $\theta_f^{[\tau]} = -1$.

---

## 4. Detector arguments and restricted FDLC obstruction

We now prove with complete rigor that our fixed-point mixed state $\rho = \rho_{\mathrm{Haah}}^F$ (and, for Theorems 4.1, 4.3, and 4.6, any fixed-point state of Theorem 2.2) hosts excitations completely invisible to every remaining strong remote detector, and that $\rho_{\mathrm{Haah}}^F$ cannot be two-way mapped by FDLCs to and from any state $\rho_{\mathrm{ref}} = |\Phi\rangle\langle\Phi|_P \otimes \rho_{\mathrm{mob}} \otimes \bigotimes_\alpha \rho_{\mathrm{2D}}^{(\alpha)}$.

### 4.1 Complete Invisibility to Every Remaining Remote Detector

**Proposition 4.1 (Exact Operator-Level Transparency).** *Let $\rho = \frac{1}{d_{\mathcal{C}}} \Pi_{\mathcal{S}_{\mathrm{str}}}$ be the $p = 1/2$ state of Theorem 2.2. Let $M = \prod_{\sigma \in \Sigma} L_\sigma$ be any open strong fracton move operator, and let $D$ be **any** unitary operator (not necessarily Pauli or local) satisfying the strong-symmetry condition $D\rho = e^{i\phi}\rho$. Then*
$$D M D^\dagger M^\dagger \rho = +\rho. \tag{4.1}$$
*Equivalently, $\Theta_{\mathrm{str}}(a, d) = 0$ for every $a \in S_{\mathrm{str}}(\rho)$ and every remaining strong remote detector $d \in D_{\mathrm{str}}(\rho)$.*

*Proof.* Since $D$ is unitary and $D\rho = e^{i\phi}\rho$, taking adjoints gives $\rho D^\dagger = e^{-i\phi}\rho$ and left-multiplying by $D^\dagger$ gives $D^\dagger \rho = e^{-i\phi}\rho$. By Theorem 2.2(1), every $L_\sigma$ commutes with every generator of $\mathcal{S}_{\mathrm{str}} = \langle \tilde{B}_\lambda^{(s)}, \mathcal{S}_T \rangle$, so $M \Pi_{\mathcal{S}_{\mathrm{str}}} = \Pi_{\mathcal{S}_{\mathrm{str}}} M$, i.e. $M\rho = \rho M$ and $M\rho M^\dagger = \rho$. Therefore:
$$D M D^\dagger M^\dagger \rho = D M D^\dagger \rho M^\dagger = e^{-i\phi} D (M \rho M^\dagger) = e^{-i\phi} D \rho = e^{-i\phi} e^{i\phi} \rho = +\rho. \qquad \blacksquare$$

### 4.2 What is required of a forward channel

The comparison below uses only the local Pauli generators, the actual output purity on a subsystem, and the three cleaners. The earlier attempts to exclude a reference by classifying its remote sectors are unnecessary here and are withdrawn as general assertions. In particular a linear expansion of a dressed operator in correctable Pauli errors would not by itself prove a product of endpoint unitaries.

### 4.3 What is required of a reverse channel

It suffices to reproduce three extremal expectations. The target need not be pure. A convex decomposition preserves all three equalities on almost every component. This reduction does not turn a general quantum resource into a classical one. Section 4.4 gives a quantitative one-way inequality, while §4.5 uses both channels to prove an exact obstruction.

### 4.4 Theorem C (revised): a uniform obstruction for mixtures of circuit outputs

**Scope.** Let $\mathcal C_R$ be the convex hull of outputs of local preparation circuits on product inputs with a Stinespring light cone of radius at most $R$. Product ancillary sites, local discards and spatially nonuniform gates are allowed. Depth and range are bounded independently of system size and of the mixture label. There is **no locality condition on the mixing law**. Thus a random common bit copied to every spin, an arbitrary correlated diagonal probability distribution and any classically indexed mixture of uniformly shallow channels on product states are included. A common bit with nonzero variance cannot be generated from a product input by a single bounded-depth circuit, since separated output light cones are independent. This is why the convex hull matters.

**Theorem 4.6.** Suppose the target $\rho$ has three Hermitian Pauli moves $M_i$ with the separated cones and pairwise anticommutation of Proposition 3.3, and Hermitian unitary cleaners $S_{ij}$ with $S_{ij}\rho=\rho$ such that $M_iM_j S_{ij}$ avoids an arbitrarily large central ball. For every fixed $R$ and sufficiently large systems, every $\sigma\in\mathcal C_R$ satisfies
$$
 \tfrac12\|\sigma-\rho\|_1\ \ge\ 1/15552 .
$$
In fact $\sum_{i<j}(1-\operatorname{Re}\operatorname{Tr} S_{ij}\sigma)\ge1/2592$. This applies to the twisted Haah construction at $p=1/2$ by Proposition 3.3. Only the three cleaning constraints on the target are used. It also applies whenever those constraints persist at another noise strength.

**Proof.** Fix a pure product input $|o\rangle$ including local ancillas, a local unitary dilation $U$ and the output $\sigma_\lambda$ after discards. Pull back the three moves to $A_i=U^\dagger(M_i\otimes I)U$. They are involutions and anticommute. Their supports are in the $R$-thickened arms. Conjugation by $A_i$ has light-cone radius at most $2R$, independent of the length of the arm. Write $|\phi_i\rangle=A_i|o\rangle$ and
$$
 e^2=2\sum_{i<j}(1-\operatorname{Re}\operatorname{Tr} S_{ij}\sigma_\lambda).
$$
We prove $e\ge1/36$ for each component, without any clustering hypothesis on a mixture.

Choose a central ball $C$ large enough that the three thickened arms outside it are pairwise disjoint. This can be done at fixed $R$ because the closed cones in §3.1 have disjoint directions. Choose a larger concentric ball $D$ with buffer width greater than $4R$ and choose the cleaning radius greater than the radius of $D$ plus $3R$. Finally choose a sufficiently large move scale and torus to avoid periodic shortcuts. All choices work uniformly for the component circuits.

Let $N$ be the pullback of $M_i M_j S_{ij}$. Then $\|\phi_j-A_i N|o\rangle\|\le e$, since the squared error is the squared norm of $(1-S_{ij})$ acting on the dilated output. But $A_i N A_i$ is a unitary outside $D$ by the chosen margins. Thus the reductions of $\phi_i$ and $\phi_j$ on $D$ have trace distance at most $e$. Reverse order of a pair just changes the irrelevant sign of its cleaned product.

For each $i$, the collar $D\setminus C$ in state $\phi_i$ has probability at least $1-e$ of being the original product ket. Indeed only the part on arm $i$ can differ from the product. That whole part is exactly unchanged for $\phi_j$, $j\ne i$, so a single projector on it gives the estimate with no volume loss. In $\phi_i$ the reductions on $C$ and on $D^c$ factorize exactly, by disjoint backward light cones on a product input. By purity their joint density matrix has the same nonzero spectrum as the collar. Its largest eigenvalue is at least $1-e$. Therefore the largest eigenvalue on $C$ is at least $1-e$.

Take a leading central eigenvector of $\phi_1$. Its weight in each of the other central marginals is at least $1-2e$. For $e<1/36$, projecting each $\phi_i$ onto this vector and normalizing gives a product of the common central ket with a pure exterior ket, with vector norm error at most $2\sqrt e$. Outside $C$ the latter ket can differ from $o$ only on the exclusive part of arm $i$. Hence there are unitaries $w_i$ on those exclusive parts and one common unit vector $v$ (the central ket times the original exterior) such that
$$
 B_i=w_i^\dagger A_i,\qquad \|B_i|o\rangle-v\|\le2\sqrt e .
$$
These exterior unitaries may be large, but commute with the other arms and with each other. Thus $B_i B_j=-B_j B_i$, and $\|B_i v+B_j v\|\le4\sqrt e$ for all three pairs. Adding two pair sums and subtracting the third gives $2\le12\sqrt e$, a contradiction.

The bound on $e^2$ is linear in the output and therefore passes to arbitrary mixtures by averaging. Since $\operatorname{Tr} S_{ij}\rho=1$, the sum of the three deficits is at most $6\,d_{\rm tr}(\sigma,\rho)$. This proves both inequalities. No claim about a product preparation of the mixture itself enters the proof.

**Implication for comparisons.** If a reference is a product of any uniformly shallow pure factor with any number of mobile or layer factors jointly admitting the above decomposition with uniform circuit bounds and bounded local geometry, composition with a proposed reverse FDLC leaves it in such a convex hull. Theorem C excludes even this one direction, hence also equivalence. The statement also covers global classical constraints on the component labels. It does **not** follow from absence of a statistical anomaly that a reference admits this decomposition. In particular a general pure gapped factor with trivial sectors need not be treated as a bounded-depth circuit output. Section 4.5 handles arbitrary pure factors in an exact round trip by a separate argument. No classification by a label such as Rep(G), 2Rep(G) or 2Vect is used to assert membership.

---

### 4.5 Exact obstruction with an arbitrary pure factor

**Theorem D.** For the dephased Haah family at $p=1/2$, take exact equality of density matrices on arbitrarily large finite tori and uniform finite-depth channels with product ancillas. There are no two such channels
$$
  \rho \ \longrightarrow\ |\Phi\rangle\langle\Phi|\otimes \omega
  \ \longrightarrow\ \rho
$$
if $\omega$ is in the class $\mathcal C_R$ of §4.4, including an absent factor. The pure state is arbitrary. It need not be a circuit state, a stabilizer state, or even a ground state. This proves the pure-state part of the comparison and covers arbitrary long-range classical mixtures in the extra factors. No detector-completeness assumption, statistical classification of the reference, or approximation of its pure part by a circuit enters the proof.

**Input facts.** On each torus choose the parent in a joint eigenstate of all Gauss operators and all closed forward moves, including noncontractible ones. These commute. The corresponding binary stabilizer ranks sum to the number of qubits by rank-nullity for the boundary map. One can always use the eigenvalue signs of this choice in the local commuting Hamiltonian. None of the following uses an all-plus convention. After the dual twirl only signed closed forward moves remain. Indeed the forward products lie in the commutant, and a pure $X$ factor commutes with every dual generator only if it is identity. The state is invariant under conjugation by each $L_\sigma$ and $\tilde L_\sigma$. Two properties will be used.

1. On adding product zero ancillas the analogous local generators are $L_\sigma,\tilde L_\sigma,Z_a$. A Pauli $P$ on any set $T$ commuting with every dual generator meeting $T$ and every ancillary $Z_a$ on $T$ is a phase times a product of forward generators centered in $T$ and the ancillary $Z$ operators there. Multiply by the forward generators specified by its system $Z$ bits to cancel those bits. The remaining system operator is pure $X$ and must commute with every dual generator. This proves the assertion even for a region wrapping the torus.
2. A bounded ball and a set separated from it by a sufficiently wide constant gap have **product** joint marginal. Indeed a stabilizer supported in their union splits into two closed products. Its forward coefficient vector is its $Z$ pattern. The two parts have disjoint boundary neighborhoods by finite range and their boundaries sum to zero, so each boundary is zero. Their dressed supports are disjoint too. Each factor with its eigenvalue sign is retained, so the stabilizer expansion of the joint marginal factors. The same works if only the ball part is known to be a local stabilizer, since the other part is then obtained by multiplication. For that version a closed vector on a nonwrapping ball lifts to a Laurent syzygy and is generated by $(f_2,f_1)^t$ by coprimality. Product ancillas and bounded-depth maps preserve this independence after increasing the gap by twice their causal radius.

**Branch reduction.** Discard the mixed output of the first channel, obtaining exactly $\Phi$. For the reverse direction choose one pure circuit dilation of a component of $\omega$ and absorb its preparation into the reverse circuit. Each of the three cleaner expectations of the mixture equals one. Since one is the maximum, almost every branch satisfies all three constraints simultaneously. Fix such a branch. The combined input to its reverse dilation $U$ is a pure state $\psi=\Phi\otimes|0\cdots0\rangle$. It is itself obtained exactly as a pure output from $\rho$ by the forward channel with fresh ancillas. Thus for a forward dilation $V$,
$$
 V\sigma V^\dagger=|\psi\rangle\langle\psi|\otimes\zeta,\qquad
 \sigma=\rho\otimes |0\cdots0\rangle\langle0\cdots0|.
$$
Purity forces the product with the discarded registers. The branch needs to reproduce only the cleaner constraints. Define $A_i=U^\dagger(M_i\otimes I)U$ and $\phi_i=A_i\psi$. The $A_i$ anticommute, and the cleaner argument of §4.4 with zero error gives identical reductions of all $\phi_i$ on any prescribed fixed central ball once the move scale is large enough. This identity uses no product hypothesis on $\psi$.

**From local equality to equality on a punctured region.** Write $r$ for the forward radius. Fix a region $B$ on the pure registers. Suppose $\phi$ is pure there and agrees with $\psi$ on every patch of radius $2r_0+2r+2$ about each site in $B$ (increase $r_0$ to cover every generator). Then
$$
  (\phi)_B=(\psi)_B.
$$
Here $(\phi)_B$ denotes the reduction of the projector. This implication is special to a pure output of this forward map.

To see it, set $T=N_r(B)$ on the input lattice and take **all** generators $h$ from item 1 meeting $T$. The support of $VhV^\dagger$ lies in one of the indicated patches, including garbage sites. It preserves $\psi\otimes\operatorname{supp}\zeta$ and acts there as $I\otimes H_h$ for a unitary $H_h$ on the garbage support preserving $\zeta$. Equality on the pure-register part of this patch gives a unitary on its pure-register complement carrying $\psi$ to $\phi$ by Schmidt decomposition. It commutes with $VhV^\dagger$. Consequently the action on $\phi\otimes\operatorname{supp}\zeta$ is given by the **same** $H_h$. Different generators can use different complement unitaries. Since the resulting subspace is common and invariant, every word in the generators has identical expectation on the two dilated states.

Pull $|\phi\rangle\langle\phi|\otimes\zeta$ back by $V$ to get $\sigma'$. Both $\sigma'$ and $\sigma$ are invariant under every indicated $h$. For a Pauli on $T$, anticommutation with one such $h$ makes both expectations zero. Otherwise item 1 writes it as a phase times a word in the indicated generators, so both expectations agree again. This proves equality on $T$ and hence on $B$ after applying $V$. There is no assumption that a general locally invisible excitation is invisible on a large region.

**Geometry.** Choose a central ball $C$ sufficiently large to contain all overlapping parts of the thickened arms, with a margin for the patch radius. Farther out, beyond a second fixed radius, let $E_i$ consist of the part of the patch-radius neighborhood of the support of arm $A_i$ outside that radius. These exclusive sets miss all other arms and each other. Take a common annular buffer $B_1$ just beyond $C$ and put $B_2=(C\cup B_1\cup E_i)^c$. Make the width of $B_1$ and its gap to each $E_i$ larger than the independence range in item 2, including the extra causal radii of $A_i$ (at most twice the radius of $U$). Choose the cleaning ball large enough to contain the second radius plus two patch margins. Only now choose the move and torus sizes.

Every test patch about $B=B_1\cup B_2$ either misses arm $i$ or lies in the cleaned ball outside the common overlap and misses another arm. In the second case $\phi_i$ agrees there with that other $\phi_j$, which agrees there with $\psi$. Thus the preceding implication gives $(\phi_i)_B=\psi_B$. Also in **both** $\psi$ and $\phi_i$ the following bipartite marginals are products by item 2:
$$
  C\ \text{with}\ B_2 E_i,\qquad
  C B_1\ \text{with}\ E_i.
$$
The complement $B_2$ may be large and irregular. Only the inner sets $C$ and $CB_1$ in the independence argument need fit in bounded balls.

**Splitting the two purifying ends.** For readability write $E=E_i$. In $\psi$ the first product identity allows an isometry on the support of $B_1$ splitting it as $X Y$ with a pure factor on $CX$ and a pure state on $Y B_2 E$. This follows by purifying the product marginal in its two Schmidt bases. The second product identity now gives a split of $B_2$ as $Z T'$ with pure factors on $YZ$ and $T'E$. The first split is the same for all $i$ since $B_1,C$ and their entire complement are fixed. The isometries are only changes of coordinates on marginal supports.

The identical $B$ marginal in $\phi_i$ retains the pure $YZ$ factor. In the remaining pure state on $CX T'E$, independence of $C$ from $T'E$ gives $S(X)=S(C)+S(T'E)$, and independence of $E$ from $CX$ gives $S(T')=S(E)+S(CX)$. Moreover $XT'$ is product by equality on $B$, and $CE$ is product by independence. Purity gives $S(X)+S(T')=S(C)+S(E)$. Thus $S(CX)=S(T'E)=0$. The two endpoint purifications can change only by separate unitaries on $C$ and $E$. Since the $\phi_i$ agree on $CB_1$, the first unitary can be chosen common, absorbing phases at the other end. We have obtained
$$
  A_i\psi = v_C w_i\psi,\qquad \operatorname{supp} w_i\subseteq E_i.
$$

Finally $D_i=w_i^\dagger A_i$ still anticommute pairwise and all send $\psi$ to $v_C\psi$. Hence the three unit vectors $D_i v_C\psi$ are pairwise negatives, impossible. This proves Theorem D.

**Boundary of the result.** This is an exact two-way argument. The trace-distance bound in §4.4 concerns only its own smaller reference class. Section 4.6 separately treats vanishing global errors. We have not proved that every conventional mixed mobile order or decoupled layer is a convex mixture of shallow preparations. The remaining open comparison concerns extra factors outside this class.

### 4.6 Stability for vanishing trace-distance errors

With uniform local dimensions and causal radii, Theorem D also rules out a sequence on which **both global trace-distance errors tend to zero**. This statement gives no numerical constant like the one in §4.4. Here are the details, since a termwise estimate over the Pauli basis of a growing region would be insufficient.

Fix every geometric scale up through the move length in §4.5 before taking the large-torus limit. In the reverse circuit the three nonnegative deficits have sum $o(1)$ on average. Pick a branch with sum $o(1)$. The three $\phi_i$ now have reductions differing by $o(1)$ on the fixed cleaned ball, from the vector estimate in §4.4. The forward output on the retained registers is $o(1)$ from the desired pure $\psi$. Extend it by the fresh branch ancillas as before. Its canonical input purification, after the forward dilation on the physical half, is $o(1)$ in vector norm from $\psi\otimes\chi$ for some garbage and reference ket $\chi$. Indeed the projection onto $\psi$ succeeds with probability $1-o(1)$. The two independence statements for $\psi$ and $\phi_i$ now hold to $o(1)$ in trace distance by contraction and the exact independence of the actual forward output at the specified separations.

**Uniform regional comparison.** Use the canonical vectorization $\Omega=|\sqrt{\sigma}\rangle$ on input and reference, and denote the dilation by $V$ on the physical half only. The unitaries
$$
 (VhV^\dagger)\otimes\overline h
$$
fix $V\Omega$ for every word in the local generators, since each word preserves $\sigma$. For a single generator meeting $T=N_r(B)$ they fix $(A_i\otimes I)V\Omega$ up to $o(1)$. In fact the local equality of pure-register marginals up to $o(1)$ gives a complement unitary taking $\psi$ within $o(1)$ of $\phi_i$ by purification fidelity. It commutes with the displayed unitary and gives the same approximation on the full ket by the preceding product estimate. Only a bounded number of generator centers have forward supports possibly intersecting $A_i$, since the move size is fixed. Every other displayed unitary fixes the moved vector exactly by commutation. Every word reduces to one copy at most of each Pauli generator, up to a phase that cancels under conjugate pairing. The triangle inequality therefore gives a uniform $o(1)$ bound over the **entire group**.

Pull the moved vector back by $V^\dagger$, average it under $h\otimes\overline h$ over that group and normalize. The resulting invariant vector $\Omega_i$ is within $o(1)$ of the pulled-back vector. Its reference marginal is within $o(1)$ of that of $\Omega$, since the move acted only on the physical registers. To compare an arbitrary norm-one observable supported in $T$, twirl it by the group. This changes neither invariant expectation and gives a contraction $Q$. The surviving Pauli terms are words up to phases by item 1, so $Q$ is in the linear span of the group. For **either** invariant vector $\Xi$ one has
$$
 (Q\otimes I)\Xi=(I\otimes Q^t)\Xi
$$
by moving each group unitary to the other side and using linearity. The transpose has the same operator norm. Thus the reference trace-distance estimate controls the entire tested algebra with no factor depending on the size of $T$. Forward propagation proves $\|(\phi_i)_B-\psi_B\|_1=o(1)$.

**Compactness of the split.** For each $i$ only $B_2$ may grow. In the two pure vectors $\psi,\phi_i$ the sum of the two support spaces on $B_2$ has dimension at most $2\dim(C B_1 E_i)$ by Schmidt rank. Compress that sum by one isometry for both vectors, keeping $C,B_1,E_i$ unchanged. Choose a joint subsequence for the three pairs in these bounded dimensions, padding if necessary. The limiting pairs satisfy the exact marginal and independence identities from §4.5. Their common $CB_1$ reductions agree across the three input vectors and across the three moved vectors respectively. The split of $B_1$ can be chosen from the first input alone, since any other input purifying the same $CB_1$ marginal has the same pure $CX$ factor after this split. Hence the limiting endpoint unitaries have a common $v_C$. Extending unitaries from the used supports and pulling the norm estimates back gives
$$
 \|A_i\psi-v_Cw_i\psi\|=o(1)
$$
along that subsequence. One can fix the finite local dimensions along the subsequence. No compression is applied to the physical operators in the anticommutation argument. The three anticommuting $D_i$ on the original space now give three unit vectors whose pair sums all have norm $o(1)$, contradicting the triangle inequality as in §4.4.

This stability result uses the global trace-distance convention. It does not imply the analogous statement for convergence on each fixed local observable alone, for growing-depth maps, or for unrestricted mixed comparison factors.

## 5. Summary of Exact Lattice and Algebraic Verification (`verify_all.py`)

The self-contained deterministic script `verify_all.py` executes six independent verification suites under strict warning-as-error single-threaded execution (`python3 -W error -B`, runtime $\approx 1.0\text{ s}$; full output in `verification_output.txt`):

| Suite | Verified Property | Exact Result |
|---|---|---|
| **1. Dual-Framing & Channel** | $M + M^\dagger = \partial^\dagger \partial$, $r_0 = 1$, exact channel depths, all local commutators $[L,\tilde{L}] = [A,\tilde{B}] = [\tilde{B},\tilde{B}] = [\tilde{L},\tilde{B}] = [L,\tilde{B}] = 0$ | **PASS** (Haah depth $\le 54$, weight 46 with 6 $Y$'s; fXC depth $\le 81$, 0 $Y$'s, $\tilde{B}^x\tilde{B}^y\tilde{B}^z = +I$) |
| **2. Periodic $T^3$ Audit** | Phase-tracked $-I \notin \mathcal{S}_0, \mathcal{S}_{\mathrm{str}}$, exact $k_{\mathrm{pure}}, k_{\mathrm{cl}}, k_q$, $\mathcal{C}(\mathcal{G}_{\mathrm{noise}}) = \langle L \rangle$, $\Theta_{\mathrm{str}} = 0$, finite-$p$ decay $(1-2p)^{|\operatorname{supp}(W_A)|}$ | **PASS**: Haah $L=2\dots 8$ ($N \le 1024$): $k_{\mathrm{cl}} = 6,2,14,2,6,2,30$, $k_q = 0$; fXC $(3,3,3)\dots(5,5,5)$: $k_{\mathrm{cl}} = 2L_x+2L_y+2L_z-3$, $k_q = 0$ |
| **3. Windmills & Planons** | 3-plane fractal windmills ($yz, zx, xy$, $l=2,4$) in $\rho_{\mathrm{Haah}}^F$; all 4 tetrahedral windmills & 3 dipole T-junctions in $\rho_{\mathrm{fXC}}$ | **PASS**: Haah $U_\theta = -1$ in all 3 planes; fXC $\theta_f^{[\tau]} = -1$ for all 4 windmills, $\theta(d_{x,y,z}) = +1$ (all planons bosonic) |
| **4. Origin-Cleaning & Breakability** | Full-Pauli ($X$ and $Z$) cleaning $N_{32} N_{13} N_{21} = -S_{32} S_{13} S_{21}$ outside $B_r(0)$; 7-qubit entangled circuit example of breakability | **PASS**: Haah $\min d_\infty = 3$ ($|S_{ij}| = 46,64,64$); fXC $\min d_\infty = 2$ ($|S_{ij}| = 99,126,81$); breakable overlap $= +1.000000000000$ |
| **5. No-Strings & 2D-Slab Exactness** | Irreducibility of $\bar{f}_2$ over $\mathbb{F}_2[x,y]$, exact $\mathbb{F}_4[t]$ homomorphism $\varphi(x)=t, \varphi(y)=\omega^2(t+\omega^2), \varphi(z)=\omega(t+\omega)$; 2D-slab kernel check | **PASS**: $f_1(\varphi)=f_2(\varphi)=0$, distinct roots $\{0,\omega^2,\omega\}$; all 222 slab $\ker\partial_A$ vectors lie in $\operatorname{im}\partial_B$ on interior |
| **6. Local twirling test** | Exact GF(2) commutant of $\{\tilde{L}_\tau\}_{\tau \in U^\circ}$ on $U = [-2,2]^3$ compared with $\langle L_\sigma \rangle$ on $U^{\circ\circ}$ | **PASS**: All 446 (Haah, $N_U=250$) and all 669 (fXC, $N_U=375$) commutant basis Paulis match $\prod L_\sigma$ identically on $U^{\circ\circ}$ |

---

## 6. References

1. R. Kobayashi, A. Prem, and M. Yu, *Realizing Braided Fusion 2-Categories as (3+1)D Mixed-State Topological Orders*, arXiv:2610.03864 (2026).
2. E. Wickenden, W. Shirley, A. Beaudry, and M. Hermele, *Excitation-detector principle and the algebraic theory of planon-only abelian fracton orders*, SciPost Phys. **20**, 106 (2026), arXiv:2506.21773.
3. E. Wickenden, M. Qi, A. Dua, and M. Hermele, *Planon-modular fracton orders*, Phys. Rev. B **112**, 115129 (2025), arXiv:2412.14320.
4. H. Song, N. Tantivasadakarn, W. Shirley, and M. Hermele, *Fracton Self-Statistics*, Phys. Rev. Lett. **132**, 016604 (2024), arXiv:2304.00028.
5. W. Shirley, *Fractonic order and emergent fermionic gauge theory*, arXiv:2002.12026 (2020).
6. S. Pai and M. Hermele, *Fracton fusion and statistics*, Phys. Rev. B **100**, 195136 (2019), arXiv:1903.11625.
7. H. Song, A. Prem, S.-J. Huang, and M. A. Martin-Delgado, *Twisted fracton models in three dimensions*, Phys. Rev. B **99**, 155118 (2019), arXiv:1805.06899.
8. S. Vijay, J. Haah, and L. Fu, *Fracton topological order, generalized lattice gauge theory, and duality*, Phys. Rev. B **94**, 235157 (2016), arXiv:1603.04442.
9. W. Shirley, K. Slagle, Z. Wang, and X. Chen, *Fracton models on general three-dimensional manifolds*, Phys. Rev. X **8**, 031051 (2018), arXiv:1712.05892.
10. J. Haah, *Local stabilizer codes in three dimensions without string logical operators*, Phys. Rev. A **83**, 042330 (2011), arXiv:1101.1962.
11. J. Haah, *Commuting Pauli Hamiltonians as maps between free modules*, Commun. Math. Phys. **324**, 351–399 (2013), arXiv:1204.1063.
12. Z. Wang, Z. Wu, and Z. Wang, *Intrinsic Mixed-State Topological Order*, PRX Quantum **6**, 010314 (2025), arXiv:2307.13758.
13. R. Sohal and A. Prem, *A Noisy Approach to Intrinsically Mixed-State Topological Order*, PRX Quantum **6**, 010313 (2025), arXiv:2403.13879.
14. T. D. Ellison and M. Cheng, *Toward a Classification of Mixed-State Topological Orders in Two Dimensions*, PRX Quantum **6**, 010315 (2025), arXiv:2405.02390.
15. P.-S. Hsin, R. Kobayashi, and A. Prem, *Higher-Form Anomalies Imply Intrinsic Long-Range Entanglement*, arXiv:2504.10569 (2025).
16. S. Sang, L. A. Lessa, R. S. K. Mong, T. Grover, C. Wang, and T. H. Hsieh, *Mixed-state phases from local reversibility*, arXiv:2507.02292 (2025).
17. M. Levin and X.-G. Wen, *Fermions, strings, and gauge fields in lattice spin models*, Phys. Rev. B **67**, 245316 (2003), arXiv:cond-mat/0302460.
18. A. Kitaev, *Anyons in an exactly solved model and beyond*, Ann. Phys. **321**, 2–111 (2006), arXiv:cond-mat/0506438; T. Lan, L. Kong, and X.-G. Wen, *Classification of (3+1)D Bosonic Topological Orders: The Case When Pointlike Excitations Are All Bosons*, Phys. Rev. X **8**, 021074 (2018), arXiv:1704.04221.
