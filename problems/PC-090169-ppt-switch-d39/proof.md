# A PPT Quantum SWITCH of an Entanglement-Breaking Channel with Positive Private Capacity in Target Dimension $d = 39$

**Problem:** Physics Commons **PC-90169** (Issue `#1787`) — *What is the minimum target dimension for a PPT quantum SWITCH of an entanglement-breaking channel to have positive private capacity?*

**Claim:** **Partial result (strict improvement of the best known upper bound).** Combining `#1787` ($d_{\min} \ge 3$) with our explicit construction below establishes
$$3 \le d_{\min} \le 39,$$
strictly improving the prior best upper bound $d_{\min} \le 40$ (`#2209`).

---

## 1. Main Theorem

**Theorem 1.** *There exists an explicit entanglement-breaking (measure-and-prepare) quantum channel $\mathcal{E} : M_{39}(\mathbb{C}) \to M_{39}(\mathbb{C})$ on target dimension $d = 39$, defined using $m = 40$ explicit rank-1 Kraus operators over $\mathbb{Q}(\sqrt{7}, \sqrt{10}, \sqrt{22}, \sqrt{29}, e^{2\pi i / 5})$, such that:*
1. *(Entanglement-breaking and CPTP)* $\mathcal{E}(\rho) = \sum_{\alpha=1}^{40} K_\alpha \rho K_\alpha^\dagger$ with $K_\alpha = |\phi_\alpha\rangle\langle\psi_\alpha|$, $\|\phi_\alpha\|_2 = 1$, and $\sum_{\alpha=1}^{40} |\psi_\alpha\rangle\langle\psi_\alpha| = I_{39}$.
2. *(Full PPT across $R : BC$)* The switched channel $\mathcal{S}_{\mathcal{E},+} : M_{39}(\mathbb{C}) \to M_{39}(\mathbb{C}) \otimes M_2(\mathbb{C})$ with control state $|+\rangle_C = (|0\rangle_C + |1\rangle_C)/\sqrt{2}$ and Kraus operators
   $$V_{\alpha\beta} = \frac{1}{\sqrt{2}}\big(K_\alpha K_\beta \otimes |0\rangle_C + K_\beta K_\alpha \otimes |1\rangle_C\big)$$
   has normalized Choi state $J(\mathcal{S}_{\mathcal{E},+}) = (\operatorname{id}_R \otimes \mathcal{S}_{\mathcal{E},+})(|\Phi_{39}^+\rangle\langle\Phi_{39}^+|)$ satisfying
   $$J(\mathcal{S}_{\mathcal{E},+})^{T_R} \succeq 0$$
   across the **entire** $39 \times 78$ bipartition $R : BC$ (including all signal and relay inputs and both control sectors). In particular, $Q(\mathcal{S}_{\mathcal{E},+}) = 0$.
3. *(Strictly positive unassisted private capacity)* For an explicit exact-rational binary mixed-state ensemble $\{(1/2, \rho_0), (1/2, \rho_1)\}$, the single-letter private information satisfies
   $$P(\mathcal{S}_{\mathcal{E},+}) \ge P^{(1)}(\mathcal{S}_{\mathcal{E},+}) \ge I(X; BC) - I(X; E) > 0.000428537296595954 \text{ bits per switch use},$$
   certified rigorously in 55-digit interval arithmetic (`mpmath.iv`) with enclosure width $< 2 \times 10^{-50}$, computed directly from the explicit $1600$-dimensional Stinespring isometry $V = \sum_{\alpha,\beta} V_{\alpha\beta} \otimes |\alpha, \beta\rangle_E$ and independently cross-checked against the Choi purification formula to $> 50$ decimal digits.

---

## 2. Construction of the $d = 39$ Channel $\mathcal{E}$

### 2.1. Key Architectural Improvements Over `#2209` ($d = 40$)
The prior $d = 40$ record (`#2209`) uses $2n = 20$ signal states and $2n = 20$ dedicated relay states ($d = 4n = 40$) with $6n = 60$ Kraus operators: for each signal state $|i\rangle$, `#2209` splits the output probabilistically between $A_i = \sqrt{a}|u_i\rangle\langle i|$ and a separate relay-kick operator $B_i = \sqrt{p}|r_i\rangle\langle i|$, paired with a return operator $T_i = |u_i\rangle\langle r_i|$.

We achieve target dimension $d = 39$ (and simultaneously reduce the Kraus rank from $60$ to $40$) via two structural ideas:
1. **Coherent Superposition-Relay Elimination of $B_i$:** For each relayed signal index, instead of splitting $|i\rangle$ incoherently into $A_i$ and $B_i$, we prepare a single coherent superposition $|\tilde{u}_i\rangle = \sqrt{1 - \epsilon}\,|u_i\rangle + \sqrt{\epsilon}\,|r_i\rangle$ via $A_i = |\tilde{u}_i\rangle\langle i|$ and $T_i = |\tilde{u}_i\rangle\langle r_i|$. This eliminates all $B_j A_i$ leakage events to Eve, cuts the Kraus count by one third, and sharpens the exact PPT threshold from $\frac{a^2}{p} \le \sqrt{n}$ to $\frac{1 - \epsilon}{\epsilon} \le \sqrt{n}$ (which already boosts the private information rate at $d = 40$ from $0.00334$ bits to $0.00383$ bits).
2. **Single-Coordinate Dephasing Compression ($k_0 = 9, k_1 = 10 \implies d = 39$):** Removing the tenth Side-0 relay $|r_9\rangle$ and replacing $(A_9, T_9)$ by the computational-basis dephasing pair $A_9 = \sqrt{1-\epsilon}\,|u_9\rangle\langle 9|$, $C_9 = \sqrt{\epsilon}\,|9\rangle\langle 9|$ saves one target dimension while **preserving the exact same PPT threshold** $\left(\frac{1-\epsilon}{\epsilon}\right)^2 \le 10$ after diagonal rescaling of $|9, u_9\rangle$ by $\sqrt{1 - \epsilon}$. Balancing the Side-0 input weights as $1 : (1 - \epsilon)$ between relayed and dephased indices equalizes all cross-side $(A_i, A'_j)$ pair probabilities seen by Eve.

### 2.2. Exact Basis Decomposition and $BH(10,5)$ Unitary
Set $n = 10$, $k_0 = 9$, $k_1 = 10$, and $d = 2n + k_0 + k_1 = 39$. Decompose $\mathbb{C}^{39}$ into four mutually orthogonal coordinate subspaces:
- $S_0 = \operatorname{span}\{|0\rangle, \dots, |9\rangle\}$ (Side-0 signal states; split into $S_0^{\mathrm{rel}} = \{0, \dots, 8\}$ and $D_0 = \{9\}$),
- $S_1 = \operatorname{span}\{|10\rangle, \dots, |19\rangle\}$ (Side-1 signal states),
- $R_0 = \operatorname{span}\{|20\rangle, \dots, |28\rangle\}$ (Side-0 relays $|r_i\rangle := |20 + i\rangle$ for $i = 0, \dots, 8$),
- $R_1 = \operatorname{span}\{|29\rangle, \dots, |38\rangle\}$ (Side-1 relays $|r'_j\rangle := |29 + j\rangle$ for $j = 0, \dots, 9$).

Let $\omega_5 := e^{2\pi i / 5}$, and define the $10 \times 10$ quadratic phase table $\Phi(r, c) \in \mathbb{Z}_5$ (`#2209`, cf. `arXiv:1502.02717`) for $r = 5b + x$, $c = 5c_0 + y$ ($b, c_0 \in \{0, 1\}$, $x, y \in \{0, 1, 2, 3, 4\}$):
$$\Phi(r, c) := \begin{cases} (x y + 2 c_0 x^2) \bmod 5, & b = 0, \\ ((1 + c_0)(y^2 + x y) + 4 c_0 x^2) \bmod 5, & b = 1. \end{cases}$$
Define the $10 \times 10$ matrices
$$F_{r, c} := \frac{1}{\sqrt{10}}\,\omega_5^{\Phi(r, c)}, \qquad W_{r, c} := \sqrt{10}\,F_{r, c}^2 = \frac{1}{\sqrt{10}}\,\omega_5^{2\Phi(r, c)}.$$
As verified directly in `verify_all.py` (both combinatorially by exact difference counts mod $5$ and in 55-digit interval arithmetic to residual $\le 2.02 \times 10^{-55}$), **both $F$ and $W$ are exact $10 \times 10$ unitary matrices** ($F^\dagger F = W^\dagger W = I_{10}$) with constant entry modulus $|F_{r,c}| = 1/\sqrt{10}$.

Using the Hermitian block unitary $U = \begin{pmatrix} 0 & F \\ F^\dagger & 0 \end{pmatrix}$ on $S_0 \oplus S_1$, define two orthonormal 10-element bases of $S_1$ and $S_0$ respectively:
$$|u_i\rangle := \sum_{j=0}^{9} F_{i, j}^* |10 + j\rangle \in S_1 \quad (i = 0, \dots, 9), \qquad |v_j\rangle := \sum_{i=0}^{9} F_{i, j} |i\rangle \in S_0 \quad (j = 0, \dots, 9).$$
Observe that $\langle 10 + j | u_i \rangle = F_{i, j}^*$ and $\langle i | v_j \rangle = F_{i, j}$, hence
$$\langle i | v_j \rangle \, \langle 10 + j | u_i \rangle^* = F_{i, j}^2 = \frac{1}{\sqrt{10}} W_{i, j} \qquad \forall\, i, j \in \{0, \dots, 9\}.$$

### 2.3. Explicit Rank-1 Kraus Operators ($\epsilon = 7/29$)
Fix the single exact rational parameter
$$\epsilon := \frac{7}{29}, \qquad 1 - \epsilon = \frac{22}{29}, \qquad \frac{1 - \epsilon}{\epsilon} = \frac{22}{7}.$$
Define the unit superposition vectors:
$$|\tilde{u}_i\rangle := \sqrt{\frac{22}{29}}\,|u_i\rangle + \sqrt{\frac{7}{29}}\,|20 + i\rangle \quad (i = 0, \dots, 8), \qquad |\tilde{v}_j\rangle := \sqrt{\frac{22}{29}}\,|v_j\rangle + \sqrt{\frac{7}{29}}\,|29 + j\rangle \quad (j = 0, \dots, 9).$$
Define the $m = 40$ rank-1 Kraus operators $K_\alpha = |\phi_\alpha\rangle\langle\psi_\alpha|$ on $\mathbb{C}^{39}$:
- **Side-0 relayed ($i \in \{0, \dots, 8\}$, 18 operators):**
  $$A_i := |\tilde{u}_i\rangle\langle i|, \qquad T_i := |\tilde{u}_i\rangle\langle 20 + i|.$$
- **Side-0 dephased ($i = 9$, 2 operators):**
  $$A_9 := \sqrt{\frac{22}{29}}\,|u_9\rangle\langle 9|, \qquad C_9 := \sqrt{\frac{7}{29}}\,|9\rangle\langle 9|.$$
- **Side-1 relayed ($j \in \{0, \dots, 9\}$, 20 operators):**
  $$A'_j := |\tilde{v}_j\rangle\langle 10 + j|, \qquad T'_j := |\tilde{v}_j\rangle\langle 29 + j|.$$

---

## 3. Proof of Entanglement-Breaking and CPTP Properties

**Proposition 2.** *$\mathcal{E}(\rho) = \sum_{\alpha=1}^{40} K_\alpha \rho K_\alpha^\dagger$ is a CPTP entanglement-breaking channel, and $\mathcal{S}_{\mathcal{E},+}$ is CPTP and independent of Kraus representation.*

*Proof.* Each $K_\alpha = |\phi_\alpha\rangle\langle\psi_\alpha|$ has rank 1 with unit-norm output vector $\|\phi_\alpha\|_2 = 1$ (since $\langle u_i | 20 + i \rangle = 0$ and $\langle v_j | 29 + j \rangle = 0$, $\|\tilde{u}_i\|_2^2 = \|\tilde{v}_j\|_2^2 = \frac{22}{29} + \frac{7}{29} = 1$). Summing the POVM elements gives
$$\sum_{\alpha=1}^{40} K_\alpha^\dagger K_\alpha = \sum_{\alpha=1}^{40} |\psi_\alpha\rangle\langle\psi_\alpha| = \sum_{i=0}^{8} \big(|i\rangle\langle i| + |20 + i\rangle\langle 20 + i|\big) + \left(\frac{22}{29} + \frac{7}{29}\right)|9\rangle\langle 9| + \sum_{j=0}^{9} \big(|10 + j\rangle\langle 10 + j| + |29 + j\rangle\langle 29 + j|\big) = I_{39}.$$
Thus $\mathcal{E}(\rho) = \sum_\alpha \langle\psi_\alpha | \rho | \psi_\alpha\rangle\,|\phi_\alpha\rangle\langle\phi_\alpha|$ is a CPTP measure-and-prepare channel, hence entanglement-breaking (Horodecki–Shor–Ruskai, `quant-ph/0302031`). For the switched channel,
$$\sum_{\alpha, \beta} V_{\alpha\beta}^\dagger V_{\alpha\beta} = \frac{1}{2}\sum_{\alpha,\beta} \big(K_\beta^\dagger K_\alpha^\dagger K_\alpha K_\beta + K_\alpha^\dagger K_\beta^\dagger K_\beta K_\alpha\big) = \sum_\beta K_\beta^\dagger \Big(\sum_\alpha K_\alpha^\dagger K_\alpha\Big) K_\beta = I_{39},$$
and Kraus-representation independence holds by standard isometry invariance (`#1787`, Chiribella et al. `arXiv:1810.10457`), independently tested in `verify_all.py` under an explicit $42 \times 40$ complex isometry (residual $\le 2.99 \times 10^{-56}$). $\square$

---

## 4. Exact Analytic Proof (and 55-Digit Certification) of Full $R : BC$ PPT

### 4.1. Hadamard Control-Qubit Block Decomposition
Rotating the control qubit $C$ into the Hadamard basis $|\pm\rangle_C = (|0\rangle_C \pm |1\rangle_C)/\sqrt{2}$ writes $V_{\alpha\beta} = \frac{1}{2}(K_\alpha K_\beta + K_\beta K_\alpha) \otimes |+\rangle_C + \frac{1}{2}(K_\alpha K_\beta - K_\beta K_\alpha) \otimes |-\rangle_C$. Under the index involution $(\alpha, \beta) \leftrightarrow (\beta, \alpha)$, the symmetric part is even and the commutator is odd, so the $|+\rangle\langle -|_C$ and $|-\rangle\langle +|_C$ blocks of $J(\mathcal{S}_{\mathcal{E},+})$ vanish identically (`#1787`). Hence
$$J(\mathcal{S}_{\mathcal{E},+}) = J_+ \otimes |+\rangle\langle +|_C + J_- \otimes |-\rangle\langle -|_C, \qquad J_\pm = \frac{1}{2}\big(J(\mathcal{E}^2) \pm X\big),$$
where $J(\mathcal{E}^2)$ is the normalized Choi state of $\mathcal{E}^2$ and $X := \frac{1}{d}\sum_{r,r'=0}^{d-1} |r\rangle\langle r'|_R \otimes \mathcal{X}(|r\rangle\langle r'|)_B$ with $\mathcal{X}(\rho) := \sum_{\alpha,\beta} K_\alpha K_\beta \rho (K_\beta K_\alpha)^\dagger$.
Since $T_R$ acts only on $R$, $J(\mathcal{S}_{\mathcal{E},+})^{T_R} \succeq 0$ holds if and only if **both** $d \cdot J_+^{T_R} \succeq 0$ and $d \cdot J_-^{T_R} \succeq 0$ on $\mathbb{C}^{39}_R \otimes \mathbb{C}^{39}_B$.

### 4.2. General Rank-1 Formula for $d \cdot J(\mathcal{E}^2)^{T_R}$ and $d \cdot X^{T_R}$
Let $c_{\alpha\beta} := \langle\psi_\alpha | \phi_\beta\rangle$ and $H_{\alpha\beta} := c_{\alpha\beta} c_{\beta\alpha}^*$. Because $K_\alpha K_\beta = c_{\alpha\beta} |\phi_\alpha\rangle\langle\psi_\beta|$, direct substitution into $\mathcal{E}^2(|r'\rangle\langle r|)$ and $\mathcal{X}(|r'\rangle\langle r|)$ yields the exact identities
$$d \cdot J(\mathcal{E}^2)^{T_R} = \sum_{\alpha,\beta=1}^{m} |c_{\alpha\beta}|^2 \, |\psi_\beta\rangle\langle\psi_\beta|_R \otimes |\phi_\alpha\rangle\langle\phi_\alpha|_B, \qquad d \cdot X^{T_R} = \sum_{\alpha,\beta=1}^{m} H_{\alpha\beta} \, \big(|\psi_\alpha\rangle_R \otimes |\phi_\alpha\rangle_B\big)\big(\langle\psi_\beta|_R \otimes \langle\phi_\beta|_B\big).$$

### 4.3. Exact Evaluation of $H$ and $d \cdot J_\pm^{T_R}$ for Our $d = 39$ Channel
Using the mutual orthogonality of $S_0, S_1, R_0, R_1$, we list every nonzero entry of $H_{\alpha\beta} = c_{\alpha\beta} c_{\beta\alpha}^*$:
1. **Cross-side pairs $(A_i, A'_j)$ and $(A'_j, A_i)$ ($i, j \in \{0, \dots, 9\}$):**
   - For $i \in \{0, \dots, 8\}$: $c_{A_i, A'_j} = \langle i | \tilde{v}_j \rangle = \sqrt{\frac{22}{29}} F_{i, j}$ and $c_{A'_j, A_i} = \langle 10+j | \tilde{u}_i \rangle = \sqrt{\frac{22}{29}} F_{i, j}^*$, so
     $$H_{A_i, A'_j} = \frac{22}{29} F_{i, j}^2 = \frac{22}{29\sqrt{10}} W_{i, j}, \qquad H_{A'_j, A_i} = H_{A_i, A'_j}^*.$$
   - For $i = 9$: $c_{A_9, A'_j} = \sqrt{\frac{22}{29}}\langle 9 | \tilde{v}_j \rangle = \frac{22}{29} F_{9, j}$ and $c_{A'_j, A_9} = \langle 10+j | u_9 \rangle = F_{9, j}^*$, so again
     $$H_{A_9, A'_j} = \frac{22}{29} F_{9, j}^2 = \frac{22}{29\sqrt{10}} W_{9, j}, \qquad H_{A'_j, A_9} = H_{A_9, A'_j}^*.$$
2. **Diagonal entries of $H$:**
   - $H_{T_i, T_i} = |c_{T_i, T_i}|^2 = |\langle 20+i | \tilde{u}_i\rangle|^2 = \frac{7}{29}$ ($i = 0, \dots, 8$),
   - $H_{T'_j, T'_j} = |c_{T'_j, T'_j}|^2 = |\langle 29+j | \tilde{v}_j\rangle|^2 = \frac{7}{29}$ ($j = 0, \dots, 9$),
   - $H_{C_9, C_9} = |c_{C_9, C_9}|^2 = \big|\sqrt{\frac{7}{29}}\langle 9 | 9 \rangle\big|^2 = \frac{7}{29}$.
3. **All other entries of $H$ are identically zero:** Every pair involving $(T_i, A_{i'})$, $(T_i, A'_j)$, $(T'_j, A_i)$, $(T'_j, A'_{j'})$, $(C_9, A_i)$, $(C_9, A'_j)$, $(C_9, T_i)$, $(C_9, T'_j)$, $(A_i, A_{i'})$, $(A'_j, A'_{j'})$, $(T_i, T_{i'})$ ($i \ne i'$), $(T'_j, T'_{j'})$ ($j \ne j'$), or $(T_i, T'_j)$ has at least one vanishing factor $c_{\alpha\beta} = 0$ or $c_{\beta\alpha} = 0$ by subspace orthogonality.

Define the $20$ **orthonormal** active vectors $|w_0\rangle, \dots, |w_{19}\rangle \in \mathbb{C}^{39}_R \otimes \mathbb{C}^{39}_B$:
$$|w_i\rangle := |i\rangle_R \otimes |\tilde{u}_i\rangle_B \;(i = 0,\dots,8), \qquad |w_9\rangle := |9\rangle_R \otimes |u_9\rangle_B, \qquad |w_{10+j}\rangle := |10+j\rangle_R \otimes |\tilde{v}_j\rangle_B \;(j = 0,\dots,9).$$
Orthonormality $\langle w_u | w_v \rangle = \delta_{uv}$ is immediate because the $R$-coordinates $\{0, \dots, 19\}$ are mutually distinct and every $B$-factor has unit norm. Notice that $|\psi_{A_9}\rangle_R \otimes |\phi_{A_9}\rangle_B = \sqrt{\frac{22}{29}}\,|w_9\rangle$, whereas $|\psi_{A_i}\rangle_R \otimes |\phi_{A_i}\rangle_B = |w_i\rangle$ ($i < 9$) and $|\psi_{A'_j}\rangle_R \otimes |\phi_{A'_j}\rangle_B = |w_{10+j}\rangle$.

Next, extract the diagonal terms of $39 \cdot J(\mathcal{E}^2)^{T_R}$ supported on $\operatorname{span}\{|w_0\rangle, \dots, |w_{19}\rangle\}$:
- For $i \in \{0, \dots, 8\}$: the term $(\alpha, \beta) = (T_i, A_i)$ contributes $|c_{T_i, A_i}|^2 |i\rangle\langle i|_R \otimes |\tilde{u}_i\rangle\langle\tilde{u}_i|_B = \frac{7}{29}\,|w_i\rangle\langle w_i|$.
- For $i = 9$: the term $(\alpha, \beta) = (A_9, C_9)$ contributes $|c_{A_9, C_9}|^2 \left(\frac{7}{29}|9\rangle\langle 9|_R\right) \otimes |u_9\rangle\langle u_9|_B = \frac{22}{29}\cdot\frac{7}{29}\,|w_9\rangle\langle w_9|$.
- For $j \in \{0, \dots, 9\}$: the term $(\alpha, \beta) = (T'_j, A'_j)$ contributes $|c_{T'_j, A'_j}|^2 |10+j\rangle\langle 10+j|_R \otimes |\tilde{v}_j\rangle\langle\tilde{v}_j|_B = \frac{7}{29}\,|w_{10+j}\rangle\langle w_{10+j}|$.

Now compare the diagonal terms of $39 \cdot X^{T_R}$ against the matching diagonal terms of $39 \cdot J(\mathcal{E}^2)^{T_R}$:
- $(\alpha, \beta) = (T_i, T_i)$ gives $\frac{7}{29}|20+i, \tilde{u}_i\rangle\langle 20+i, \tilde{u}_i|$ in **both** $39 \cdot J(\mathcal{E}^2)^{T_R}$ and $39 \cdot X^{T_R}$ (so it equals $\frac{7}{29} \ge 0$ in $39 \cdot J_+^{T_R}$ and cancels identically to $0$ in $39 \cdot J_-^{T_R}$).
- $(\alpha, \beta) = (T'_j, T'_j)$ gives $\frac{7}{29}|29+j, \tilde{v}_j\rangle\langle 29+j, \tilde{v}_j|$ in both (giving $\frac{7}{29}$ in $J_+^{T_R}$ and $0$ in $J_-^{T_R}$).
- $(\alpha, \beta) = (C_9, C_9)$ gives $\frac{49}{841}|9, 9\rangle\langle 9, 9|$ in both (giving $\frac{49}{841}$ in $J_+^{T_R}$ and $0$ in $J_-^{T_R}$).

Combining all terms gives the **exact** decomposition of the full $1521 \times 1521$ partial-transposed Choi blocks:
$$39 \cdot J_\pm^{T_R} = \frac{1}{2} \sum_{u,v=0}^{19} \big(M_{\mathrm{act}}^\pm\big)_{u, v}\,|w_u\rangle\langle w_v| \;+\; \bigoplus_{r=0}^{38} |r\rangle\langle r|_R \otimes R_\pm^{(r)},$$
where:
1. The $20 \times 20$ active coherence matrix is
   $$M_{\mathrm{act}}^\pm = D_{\mathrm{scale}} \begin{pmatrix} \frac{7}{29} I_{10} & \pm \frac{22}{29\sqrt{10}} W \\ \pm \frac{22}{29\sqrt{10}} W^\dagger & \frac{7}{29} I_{10} \end{pmatrix} D_{\mathrm{scale}}, \qquad D_{\mathrm{scale}} := \operatorname{diag}\!\Big(\underbrace{1,\dots,1}_{9},\, \sqrt{\tfrac{22}{29}},\, \underbrace{1,\dots,1}_{10}\Big).$$
   Since $W \in U(10)$ is unitary, the inner $20 \times 20$ block has exact eigenvalues
   $$\mu_\pm = \frac{7}{29} \pm \frac{22}{29\sqrt{10}} = \frac{7\sqrt{10} \pm 22}{29\sqrt{10}}.$$
   Because $(7\sqrt{10})^2 = 490 > 484 = 22^2$, the smaller eigenvalue satisfies $\mu_- = \frac{7\sqrt{10}-22}{29\sqrt{10}} > 0.001483 > 0$. By Sylvester's law of inertia (congruence by the invertible positive diagonal matrix $D_{\mathrm{scale}}$), **both $M_{\mathrm{act}}^+$ and $M_{\mathrm{act}}^-$ are strictly positive definite**, with $\lambda_{\min}(M_{\mathrm{act}}^\pm) \ge \frac{22}{29}\mu_- > 0.001125$ (and exact value certified in 55-digit `mpmath.iv` as $\lambda_{\min}(M_{\mathrm{act}}^\pm) \approx 0.00127884544426$, with interval Cholesky minimum pivot $\ge 0.054366028222$).
2. Every diagonal remainder block $R_\pm^{(r)}$ ($r \in \{0, \dots, 38\}$) is an explicit sum of rank-1 projectors with **strictly positive rational weights**:
   - For $r = i \in \{0, \dots, 8\}$: $R_\pm^{(i)} = \frac{11}{290}\sum_{j=0}^{9} |\tilde{v}_j\rangle\langle\tilde{v}_j| \succeq 0$.
   - For $r = 9$: $R_\pm^{(9)} = \frac{11}{290}\sum_{j=0}^{9} |\tilde{v}_j\rangle\langle\tilde{v}_j| + \delta_{\pm, +}\frac{49}{841}|9\rangle\langle 9| \succeq 0$.
   - For $r = 10 + j$ ($j \in \{0, \dots, 9\}$): $R_\pm^{(10+j)} = \frac{11}{290}\sum_{i=0}^{8} |\tilde{u}_i\rangle\langle\tilde{u}_i| + \frac{121}{4205}|u_9\rangle\langle u_9| + \frac{77}{8410}|9\rangle\langle 9| \succeq 0$.
   - For $r = 20 + i$ ($i \in \{0, \dots, 8\}$, Side-0 relays): $R_\pm^{(20+i)} = \delta_{\pm, +}\frac{7}{29}|\tilde{u}_i\rangle\langle\tilde{u}_i| + \frac{11}{290}\sum_{j=0}^{9} |\tilde{v}_j\rangle\langle\tilde{v}_j| \succeq 0$.
   - For $r = 29 + j$ ($j \in \{0, \dots, 9\}$, Side-1 relays): $R_\pm^{(29+j)} = \delta_{\pm, +}\frac{7}{29}|\tilde{v}_j\rangle\langle\tilde{v}_j| + \frac{11}{290}\sum_{i=0}^{8} |\tilde{u}_i\rangle\langle\tilde{u}_i| + \frac{121}{4205}|u_9\rangle\langle u_9| + \frac{77}{8410}|9\rangle\langle 9| \succeq 0$.

Since $39 \cdot J_\pm^{T_R}$ is the sum of two positive semidefinite matrices, **$J(\mathcal{S}_{\mathcal{E},+})^{T_R} \succeq 0$ across the full $39 \times 78$ bipartition $R : BC$**.

In `verify_all.py` (Check 3), this entire identity is additionally verified entry-by-entry across all $1521 \times 1521$ entries of both $39 \cdot J_+^{T_R}$ and $39 \cdot J_-^{T_R}$ directly from the raw Kraus operators in 55-digit `mpmath.iv` (maximum off-diagonal $R$-block residual $\le 5.16 \times 10^{-57}$, maximum diagonal $R$-block residual $\le 2.47 \times 10^{-56}$, Cholesky reconstruction error $\|L_\pm L_\pm^\dagger - M_{\mathrm{act}}^\pm\|_\infty \le 1.64 \times 10^{-54}$). $\square$

---

## 5. Certified Private Capacity Lower Bound $P(\mathcal{S}_{\mathcal{E},+}) > 0$

### 5.1. Exact Rational Binary Input Ensemble
By Devetak's theorem (`quant-ph/0304127`), the unassisted private classical capacity of any channel $\mathcal{N}$ satisfies $P(\mathcal{N}) \ge P^{(1)}(\mathcal{N}) = \max_{\{p_x, \rho_x\}} \big(I(X; B) - I(X; E)\big)$, where $I(X; B) = S(\bar{\sigma}^B) - \sum_x p_x S(\sigma_x^B)$ and $I(X; E) = S(\bar{\sigma}^E) - \sum_x p_x S(\sigma_x^E)$ with $\sigma_x^B = \mathcal{N}(\rho_x)$, $\sigma_x^E = \mathcal{N}^c(\rho_x) = \operatorname{Tr}_B(V \rho_x V^\dagger)$ for a Stinespring isometry $V$ of $\mathcal{N}$, and $\bar{\sigma} = \sum_x p_x \sigma_x$.

Define the two exact rational diagonal side states on $\mathbb{C}^{39}$:
$$\sigma_0 := \frac{29}{283}\sum_{i=0}^{8} |i\rangle\langle i| + \frac{22}{283}|9\rangle\langle 9|, \qquad \sigma_1 := \frac{1}{10}\sum_{j=0}^{9} |10 + j\rangle\langle 10 + j|.$$
(Note that the weight ratio $\frac{22}{29} = 1 - \epsilon$ matches the attenuated transition probability of the dephased index $i = 9$ so that all cross-side pairs $(A_i, A'_j)$ and $(A'_j, A_i)$ occur with equal probability from Side 0 and Side 1 at the balanced prior $r_* = 283/573$.)

Choose the equiprobable ($p_0 = p_1 = \frac{1}{2}$) binary mixed-state ensemble:
$$\rho_0 := \frac{2}{3}\sigma_0 + \frac{1}{3}\sigma_1, \qquad \rho_1 := \frac{1}{3}\sigma_0 + \frac{2}{3}\sigma_1, \qquad \bar{\rho} = \frac{1}{2}(\rho_0 + \rho_1) = \frac{1}{2}\sigma_0 + \frac{1}{2}\sigma_1.$$

### 5.2. Exact Stinespring Isometry and Certified Interval Evaluation
Let $V := \sum_{\alpha=0}^{39}\sum_{\beta=0}^{39} V_{\alpha\beta} \otimes |\alpha, \beta\rangle_E : \mathbb{C}^{39} \to \mathbb{C}^{39}_B \otimes \mathbb{C}^2_C \otimes \mathbb{C}^{1600}_E$ be the explicit Stinespring isometry of $\mathcal{S}_{\mathcal{E},+}$. For any input state $\rho$, Eve's exact $1600 \times 1600$ complementary density matrix has entries
$$(\sigma^E)_{(\alpha,\beta),(\gamma,\delta)} = \operatorname{Tr}\!\big(V_{\gamma\delta}^\dagger V_{\alpha\beta} \rho\big) = \frac{1}{2}\Big(c_{\gamma\delta}^* c_{\alpha\beta} \langle\phi_\gamma | \phi_\alpha\rangle \langle\psi_\delta | \rho | \psi_\beta\rangle + c_{\delta\gamma}^* c_{\beta\alpha} \langle\phi_\delta | \phi_\beta\rangle \langle\psi_\gamma | \rho | \psi_\alpha\rangle\Big).$$
On the support of $\rho_0, \rho_1, \bar{\rho}$ (which is $S_0 \oplus S_1$), exactly $1339$ of the $1600$ environment coordinates have identically zero diagonal entry $\operatorname{Tr}(V_{\alpha\beta} \rho V_{\alpha\beta}^\dagger) = 0$ (hence identically zero rows and columns by positive semidefiniteness), leaving a $261 \times 261$ active Stinespring Gram matrix $\sigma^E$. Furthermore, $\sigma^E$ decomposes into $221$ exact orthogonal connected blocks of maximum size $21 \times 21$ (one $21 \times 21$ block, twenty $2 \times 2$ blocks, and two hundred $1 \times 1$ scalar blocks), while Bob's output blocks $\sigma^\pm$ in the $|\pm\rangle_C$ basis decompose into two orthogonal blocks of sizes $20 \times 20$ and $19 \times 19$.

To certify every von Neumann entropy $S(M) = -\sum_j \lambda_j \log_2 \lambda_j$ with **zero float64 assumptions**, `verify_all.py` executes the following rigorous interval-arithmetic pipeline at 55-digit interval precision (`mpmath.iv.dps = 55`, with 75-digit `mpmath.mp` used only to propose approximate eigenvector matrices $Q$):
1. Verify off-block leakage $\delta_{\mathrm{leak}} \ge \|M_{\mathrm{off-blk}}\|_\infty < 10^{-45}$ across the full matrix (for all $39 \times 39$ entries of $\sigma^\pm$ and all $261 \times 261$ entries of $\sigma^E$).
2. For each block $B$, certify near-unitarity $\eta \ge \|Q^\dagger Q - I\|_\infty < 10^{-35}$ in `mpmath.iv`, yielding the polar unitary bound $\|U - Q\|_2 \le \delta_U := \eta (1 - \eta)^{-3/2}$ where $U = Q(Q^\dagger Q)^{-1/2}$.
3. Compute $D = Q^\dagger B Q$ in `mpmath.iv` and bound $\Delta_{\mathrm{off}} \ge \|D_{\mathrm{off}}\|_\infty \ge \|D_{\mathrm{off}}\|_2$ and $\Delta_U := \delta_U \|B\|_\infty (1 + \sqrt{1 + \eta})$. By Weyl's eigenvalue perturbation theorem, every sorted eigenvalue of the full matrix lies strictly inside $[d_{(j)}^- - \Delta_{\mathrm{tot}},\, d_{(j)}^+ + \Delta_{\mathrm{tot}}]$ where $\Delta_{\mathrm{tot}} = \Delta_{\mathrm{off}} + \Delta_U + \delta_{\mathrm{leak}}$.
4. Enclose $h(x) = -x \log_2 x$ on each clipped interval $[\max(0, a_j), \min(1, b_j)]$ using exact unimodality of $h$ on $[0, 1]$ (unique maximum at $1/e$), summing in 55-digit `mpmath.iv`.
5. Independently cross-check $S(\sigma_x^E)$ against the Choi purification formula $S(\omega_+(\rho_x)) + S(\omega_-(\rho_x))$ where $\omega_\pm(\rho) = 39\,(\sqrt{\rho}^T \otimes I_B) J_\pm (\sqrt{\rho}^T \otimes I_B)$.

### 5.3. Certified Numerical Results (`verify_all.py`)
Running `python3 -I verify_all.py` (exact transcript in `verification_output.txt`, exit code `0`) certifies:

| Quantity | 55-Digit Certified Interval (bits) | Stinespring vs. Choi Discrepancy |
| :--- | :--- | :--- |
| $S(\bar{\sigma}^{BC})$ | $[5.33113409441683663224,\; 5.33113409441683663224]$ | — |
| $S(\bar{\sigma}^{E})$ | $[7.918925626296994853104,\; 7.918925626296994853104]$ | $\le 1.06 \times 10^{-51}$ |
| $S(\sigma_0^{BC})$ | $[5.304149966981214415799,\; 5.304149966981214415799]$ | — |
| $S(\sigma_0^{E})$ | $[7.890703987658522181351,\; 7.890703987658522181351]$ | $\le 8.63 \times 10^{-52}$ |
| $S(\sigma_1^{BC})$ | $[5.316134856703286516687,\; 5.316134856703286516687]$ | — |
| $S(\sigma_1^{E})$ | $[7.906020974379487102322,\; 7.906020974379487102322]$ | $\le 1.22 \times 10^{-51}$ |
| $I(X; BC)$ | $[0.02099168257458616599652891,\; 0.02099168257458616599652891]$ | — |
| $I(X; E)$ | $[0.02056314527799021126700867,\; 0.02056314527799021126700867]$ | — |
| **$P^{(1)}(\mathcal{S}_{\mathcal{E},+})$** | **$[0.0004285372965959547295202379,\; 0.0004285372965959547295202379]$** | **width $= 1.87 \times 10^{-50}$** |

Therefore,
$$P(\mathcal{S}_{\mathcal{E},+}) \ge P^{(1)}(\mathcal{S}_{\mathcal{E},+}) > 0.000428537296595954 > 0 \text{ bits per switch use},$$
completing the proof of Theorem 1 and establishing **$3 \le d_{\min} \le 39$**. $\blacksquare$

---

## 6. Negative and Sensitivity Controls

All five independent controls in `verify_all.py` pass in 55-digit interval arithmetic:
1. **Zero quantum capacity consistency:** $I_c(\bar{\rho}, \mathcal{S}_{\mathcal{E},+}) = S(\bar{\sigma}^{BC}) - S(\bar{\sigma}^E) \in [-2.58779153188, -2.58779153188] < 0$, consistent with $Q(\mathcal{S}_{\mathcal{E},+}) = 0$ forced by PPT.
2. **Non-switched EB channel $\mathcal{E}$:** On the exact same binary ensemble, the unswitched channel $\mathcal{E}$ yields $I(X; B)_{\mathcal{E}} - I(X; E)_{\mathcal{E}} \in [-0.00173960853682, -0.00173960853682] < 0$ (and $P(\mathcal{E}) = 0$ identically since $\mathcal{E}$ is entanglement-breaking).
3. **Sharp PPT threshold sensitivity:** Reducing $\epsilon$ slightly from $7/29$ ($\left(\frac{22}{7}\right)^2 = \frac{484}{49} < 10$) to $6/25$ ($\left(\frac{19}{6}\right)^2 = \frac{361}{36} > 10$) violates PPT with a certified negative eigenvalue $\lambda_{\min}(M_{\mathrm{act}}^\pm) \in [-0.000333102172797, -0.000333102172797] < 0$.
4. **Dimension $d = 2$ baseline (`#1787`):** The completely depolarizing qubit channel $\mathcal{D}_2$ yields $\lambda_{\min}(J_\pm^{T_R}) = 1/16 = 0.0625$ (PPT and separable by Horodecki `quant-ph/9605038`, forcing $P(\mathcal{S}_{\mathcal{D}_2,+}) = 0$).
5. **Phase-table rigidity:** All $100/100$ single-entry mod-$5$ perturbations of $\Phi(r, c)$ break the simultaneous unitarity of $F$ and $W = \sqrt{10}\,F^{\circ 2}$.

---

## 7. Open Regime Remaining

Whether any target dimension $d \in \{3, 4, \dots, 38\}$ admits a PPT quantum SWITCH of an entanglement-breaking channel with positive private capacity remains open. Notably, our exploration identified strictly interior PPT **bound-entangled** quantum switches of EB channels already at $d = 3$ (realignment norm $\|R(J_-/\operatorname{Tr}(J_-))\|_1 > 1.12 > 1$), showing that the PPT-versus-separable barrier for switched EB channels breaks down immediately at $d = 3$, whereas converting that bound entanglement into positive private information below $d = 39$ remains an open challenge.
