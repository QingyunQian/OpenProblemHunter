# Uniform Exponential Return Bounds and Strict Néel Isolation in the Bare PXP Chain

**Problem:** Physics Commons PC-324 — Bare unit-amplitude PXP ring $H = \sum_{j \in \mathbb{Z}_L} P_{j-1} X_j P_{j+1}$ ($\hbar = 1$), return probability $F_I(t) = |\langle I | e^{-itH} | I \rangle|^2$ for blockade-allowed computational basis states $I \in \mathcal{F}_L$.

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou); Homepage/GitHub: `https://github.com/QingyunQian`)

**Context and Earlier Work Built On:**
This package substantially strengthens our earlier Physics Commons solution `#1187` (`QingyunQian/pc324-pxp-returns`, commit `520757fcd45a815e6d5887d514574c84ecdc0403`, certifying $(0.9992)^{\lfloor L/42\rfloor}$ for $p \le 7$ on $t \in [2, 7]$) and the subsequent community review and four-pair strengthening `#1193` by Xinglang Zhang and Zhiqing Cui (certifying $(0.9883)^{\lfloor L/36\rfloor}$ for $p \le 7$ on $t \in [2, 7]$), building on the half-time parity-reflection framework of `#117` and the exact-blockade basis context of `#1102`.

---

## Summary of Main Results

All bounds below are **100% computer-assisted proofs verified in pure fixed-point integer arithmetic (`int64_t`/`__int128`) and exact arbitrary-precision rational arithmetic (`fractions.Fraction`)**, with zero trust placed in floating-point arithmetic, BLAS/LAPACK, or numerical ODE solvers. Floating-point SVD and eigendecompositions are used exclusively as untrusted oracles to propose integer witness matrices, which are then independently certified via exact integer Sylvester's criterion, exact integer Gershgorin diagonal dominance, or an exact 3-step `__int128` positive-operator spectral certificate.

### Theorem 1 (Universal All-Basis-States Bound — Zero Periodicity Assumption)
For **every** ring length $L \ge 1$ and **every** blockade-allowed computational basis string $I \in \mathcal{F}_L$ (with **no periodicity or translation-invariance assumption whatsoever**):

1. **(Theorem 1A — Short Time, $t \in (0, 0.40]$):**
   $$F_I(t) \le \left(1 - \frac{33}{50}\,t^2\right)^{\lfloor L/11 \rfloor} \le \exp\!\left(-0.66\,t^2\,\lfloor L/11\rfloor\right).$$
2. **(Theorem 1B — Macroscopic Window, $t \in [0.40, 5.10]$):**
   $$F_I(t) \le (0.99711)^{\lfloor L/28\rfloor} \qquad \left(\text{effective per-site decay rate } \gamma \ge 1.035 \times 10^{-4}\right).$$
   In particular, uniform exponential decay in $L$ holds for **every** legal computational basis state across a continuous window covering both the $Z_3$ first revival ($t \approx 3.54$) and the entire Néel first revival ($t \approx 4.78$).

### Theorem 2 (Sharp Uniform Bound for All Periodic Seeds of Period $p \le 10$ on $t \in [2, 7]$)
For **every** primitive blockade-allowed periodic word $w$ of minimal period $p \le 10$ (covering all **36 cyclic / 34 dihedral** equivalence classes — expanding from the 12 orbits of $p \le 7$ in `#1187`/`#1193`), **every** ring length $L \ge 1$ with $p \mid L$, and **every** $t \in [2, 7]$, letting $I = w^{L/p} \in \mathcal{F}_L$:

- **Exact asymptotic decay rate:** Every motif achieves a certified per-site rate $\gamma_w \ge \mathbf{0.0047214}$, attained at the Néel bottleneck (`01`, $t \in [4.79, 4.80]$):
  $$F_I(t) \le \min\!\Big(1,\; 1.25\,e^{-0.00472\,L}\Big) \qquad (\text{exact certified prefactor } 1.236642 \le 1.25).$$
- **Exact single-floor closed-form bounds (valid for every $L \ge 1$ with $p \mid L$):**
  $$F_I(t) \le (0.6985)^{\lfloor L/76 \rfloor} \quad (\gamma = 0.0047213), \qquad F_I(t) \le (0.8358)^{\lfloor L/48 \rfloor} \quad (\gamma = 0.0037368).$$
  Note that $(0.6985)^{\lfloor L/76 \rfloor}$ retains **100% of the bottleneck decay rate** and holds by trivial all-$L$ dominance ($76 = 2 \times 38$ with $0.835762^2 = 0.698498 < 0.6985$ on every cell with $d=38$, and $d \le 48 < 76$, $\text{val} \le 0.61 < 0.6985$ on every other cell!).
- **Quantitative leap:** The certified rate $\gamma \ge 0.0047214$ is **$14.4\times$ stronger than `#1193`** ($\gamma \approx 3.27 \times 10^{-4}$), **$248\times$ stronger than `#1187`** ($\gamma \approx 1.91 \times 10^{-5}$), and reaches **$33.7\%$ of the true asymptotic Néel physical ceiling** $\gamma_{\text{Néel}}^{\text{true}} \approx 0.01401$ (at $t \approx 4.78$).

### Theorem 3 (Strict Dynamical Isolation of the Néel State Across All Periods $p \le 10$)
For all **33 canonical / 35 cyclic non-Néel** primitive blockade-allowed periodic orbits of period $p \le 10$ and every $L \ge 1$ with $p \mid L$:

1. **Full window $t \in [2, 7]$ (all 33/33 non-Néel orbits):**
   $$\gamma_w \ge \mathbf{0.0124203} \quad (2.63\times \text{ certified Néel},\; 38.0\times \text{ \#1193}), \qquad F_I(t) \le \min\!\Big(1,\; 1.75\,e^{-0.01242\,L}\Big).$$
2. **Full window $t \in [2, 7]$ (32/33 non-Néel orbits — every non-Néel orbit except $Z_3$ `001`):**
   $$\gamma_w \ge \mathbf{0.0144617} > \mathbf{0.01401} = \gamma_{\text{Néel}}^{\text{true}}, \qquad F_I(t) \le \min\!\Big(1,\; 1.84\,e^{-0.01446\,L}\Big).$$
3. **Strict isolation of ALL 33/33 non-Néel orbits (including $Z_3$ `001`) on $t \in [2, 6.93]$:**
   Across the entire continuous window $t \in [2, 6.93]$ (zero gaps, covering 98.6% of $[2, 7]$ and the entire $Z_3$ first revival at $t \approx 3.54$ as well as the Néel first revival at $t \approx 4.78$), **every single one of the 33 non-Néel orbits** satisfies $\gamma_w > 0.01401 = \gamma_{\text{Néel}}^{\text{true}}$. Only in the final $0.07$ time-unit edge $t \in [6.93, 7.00]$ approaching the $Z_3$ second revival peak ($t \approx 7.08$) does the certified lower bound for `001` dip modestly from $0.01401$ to $0.0124203$.

---

## §1. Model, Parity Reflection, and Generalized Positive-Operator Half-Time Bound

Let $\mathbb{Z}_L = \{0, 1, \dots, L-1\}$ be a periodic ring of $L$ qubits, with computational basis $|x\rangle = |x_0 \cdots x_{L-1}\rangle$ ($x_j \in \{0, 1\}$), Pauli matrices $X_j, Y_j, Z_j$, and empty-site projectors $P_j = |0\rangle\langle 0|_j = \frac{1}{2}(I + Z_j)$, $Q_j = I - P_j = |1\rangle\langle 1|_j$. The **Rydberg blockade subspace** $\mathcal{F}_L \subset (\mathbb{C}^2)^{\otimes L}$ is spanned by strings $x \in \{0, 1\}^L$ having no adjacent ones ($x_j x_{j+1} = 0$ for all $j \in \mathbb{Z}_L$).

The bare unit-amplitude PXP Hamiltonian is
$$H = \sum_{j \in \mathbb{Z}_L} h_j, \qquad h_j = P_{j-1} X_j P_{j+1},$$
which preserves $\mathcal{F}_L$ and has $\|h_j\|_2 = 1$ for every $j$. Note that $H$ is real symmetric in the computational basis and invariant under spatial reflection $R: j \mapsto -j \pmod L$, so $F_{R(I)}(t) = F_I(t)$ identically.

Let $C = \prod_{j \in \mathbb{Z}_L} Z_j$ be the global parity (chiral) operator. Since $Z_j X_j Z_j = -X_j$ and $Z_j P_j Z_j = P_j$, we have $C H C = -H$. For any basis state $I \in \mathcal{F}_L$ and half-time $s = t/2$, set $|\psi_\pm(s)\rangle = e^{\mp i s H}|I\rangle$. Because $C |I\rangle = (-1)^{|I|} |I\rangle$ (where $|I| = \sum_j I_j$) and $C e^{isH} C = e^{-isH}$, we have $C |\psi_-(s)\rangle = (-1)^{|I|} |\psi_+(s)\rangle$, hence
$$F_I(2s) = |\langle I | e^{-2isH} | I \rangle|^2 = |\langle \psi_-(s) | \psi_+(s) \rangle|^2 = |\langle \psi_+(s) | C | \psi_+(s) \rangle|^2.$$

### Lemma 1.1 (Generalized Positive-Operator Half-Time Inequality)
Let $B_1, \dots, B_M \subset \mathbb{Z}_L$ be pairwise disjoint site blocks. For each $i \in \{1, \dots, M\}$, let $M_i \succ 0$ be a Hermitian positive-definite operator supported on $B_i$ (acting on the legal subspace $\mathcal{F}_{B_i}$, extended trivially by $I$ outside $B_i$, or equivalently as a positive-definite operator on $\mathcal{F}_L$ acting only on $B_i$), and let $C_i = \prod_{j \in B_i} Z_j$. Suppose there exists $\alpha > 0$ such that
$$M_i^{1/2}\,(C_i M_i C_i)\,M_i^{1/2} \succeq \alpha\, I \qquad \text{for every } i = 1, \dots, M.$$
Then, with $\tau_s(A) := e^{isH} A e^{-isH}$,
$$F_I(2s) \le \alpha^{-M}\,\left\langle I \middle| \prod_{i=1}^M \tau_s(M_i) \middle| I \right\rangle^2.$$

*Proof.* Set $\mathcal{M} = \prod_{i=1}^M M_i$. Since the blocks $B_i$ are pairwise disjoint, the operators $M_i$ and $C_i M_i C_i$ commute pairwise across distinct $i$, and $C \mathcal{M} C = \prod_{i=1}^M (C_i M_i C_i)$. Therefore
$$\mathcal{M}^{1/2}\,(C \mathcal{M} C)\,\mathcal{M}^{1/2} = \prod_{i=1}^M \left(M_i^{1/2}\,(C_i M_i C_i)\,M_i^{1/2}\right) \succeq \alpha^M I.$$
Define $X := \mathcal{M}^{-1/2} C \mathcal{M}^{-1/2}$. Then
$$X^\dagger X = \mathcal{M}^{-1/2} C \mathcal{M}^{-1} C \mathcal{M}^{-1/2} = \mathcal{M}^{-1/2}(C \mathcal{M} C)^{-1}\mathcal{M}^{-1/2} = \Big(\mathcal{M}^{1/2}(C \mathcal{M} C)\mathcal{M}^{1/2}\Big)^{-1} \preceq \alpha^{-M} I,$$
where operator inversion reverses the Loewner order on positive-definite operators. Thus $\|X\|_2 \le \alpha^{-M/2}$. By Cauchy–Schwarz,
$$|\langle \psi_+(s) | C | \psi_+(s) \rangle| = |\langle \mathcal{M}^{1/2}\psi_+(s) | X | \mathcal{M}^{1/2}\psi_+(s) \rangle| \le \|X\|_2 \cdot \|\mathcal{M}^{1/2}\psi_+(s)\|_2^2 \le \alpha^{-M/2}\langle \psi_+(s) | \mathcal{M} | \psi_+(s) \rangle.$$
Squaring both sides and rewriting $\langle \psi_+(s) | \mathcal{M} | \psi_+(s) \rangle = \langle I | \tau_s(\mathcal{M}) | I \rangle = \langle I | \prod_{i=1}^M \tau_s(M_i) | I \rangle$ completes the proof. $\blacksquare$

**Two Specializations Used in This Work:**
1. **Parity-odd witness ($M_i = I - \lambda O_i$):** If $O_i$ is Hermitian on $B_i$ with $\|O_i\|_2 \le 1$ and $C_i O_i C_i = -O_i$, and $\lambda \in (0, 1)$, then $M_i = I - \lambda O_i$ has spectrum in $[1 - \lambda, 1 + \lambda]$, commutes with $C_i M_i C_i = I + \lambda O_i$, and satisfies $M_i^{1/2}(C_i M_i C_i)M_i^{1/2} = I - \lambda^2 O_i^2 \succeq (1 - \lambda^2) I$, giving $\alpha = 1 - \lambda^2$ and spectral half-width $\sigma = \lambda$.
2. **Capped Fuchs–Caves positive operator ($M_i = Z_i / Q_M$):** Given the $k$-site reduced state $\rho = \operatorname{Tr}_{\bar B_i}|\psi_+(s)\rangle\langle\psi_+(s)|$ and its parity conjugate $\sigma_\rho = C_i \rho C_i$, the exact Fuchs–Caves quantum fidelity optimizer is $M_{\text{FC}} = \rho^{-1/2}(\rho^{1/2}\sigma_\rho\rho^{1/2})^{1/2}\rho^{-1/2} \succ 0$, which satisfies $\operatorname{Tr}(\rho M_{\text{FC}}) = F(\rho, C_i\rho C_i)^{1/2}$ and $C_i M_{\text{FC}} C_i = M_{\text{FC}}^{-1}$ identically. Applying the symmetric eigenvalue clipping $f_\Lambda(\mu) = \min(\Lambda, \max(\Lambda^{-1}, \mu))$ satisfies $f_\Lambda(\mu^{-1}) = f_\Lambda(\mu)^{-1}$, so $M_{\text{clip}} = f_\Lambda(M_{\text{FC}})$ **preserves** $C_i M_{\text{clip}} C_i = M_{\text{clip}}^{-1}$ identically while bounding the spectrum inside $[\Lambda^{-1}, \Lambda]$! After rounding to a symmetric integer matrix $Z_i / Q_M$, we certify $m_{\min} I \preceq M_i \preceq \Lambda I$ and $\alpha = 1 - \eta_R$ directly in exact `__int128` arithmetic (§4).

---

## §2. Exact PXP Truncation Bound $B_r(s) = 4 s^{r+1}/(r+1)!$ and Direct $r_{\text{calc}} \to r_0$ Transfer

Let $M$ be any Hermitian operator supported on $k$ consecutive sites $[0, k-1]$ with $m_{\min} I \preceq M \preceq \Lambda I$. Setting $c = (m_{\min} + \Lambda)/2$ and $\widetilde{M} = M - c I$, we have $\|\widetilde{M}\|_2 \le \sigma := (\Lambda - m_{\min})/2$, and every Heisenberg evolution difference satisfies $\tau_s^{(J_1)}(M) - \tau_s^{(J_2)}(M) = \tau_s^{(J_1)}(\widetilde{M}) - \tau_s^{(J_2)}(\widetilde{M})$.

For any integer interval $[a, b] \supseteq [0, k-1]$ of flip sites on a ring $\mathbb{Z}_L$ (assuming $b - a + 3 \le L$ so the projector support $[a-1, b+1]$ embeds without self-overlap), define the truncated Hamiltonian
$$H_{[a, b]} = \sum_{j = a}^{b} h_j, \qquad \tau_s^{(a, b)}(A) = e^{is H_{[a, b]}} A e^{-is H_{[a, b]}}.$$
For symmetric radius $r \ge 0$, write $H^{(r)} := H_{[-r, k-1+r]}$ and $\tau_s^{(r)} := \tau_s^{(-r, k-1+r)}$. Note that $H^{(r)}$ touches sites $[-r-1, k+r]$ (width $W = k + 2(r+1)$) and acts on the two boundary sites $-r-1$ and $k+r$ **solely through the diagonal projectors** $P_{-r-1}$ and $P_{k+r}$.

### Lemma 2.1 (Projector-Cancellation Commutator Bound — Factor of 1)
For any $m \ge 2$ and $b \ge k-1$ (with $b + m + 3 \le L$), let
$$\Delta_u^{(-m+1, b)} := \tau_u^{(-m+1, b)}(\widetilde{M}) - \tau_u^{(-m+2, b)}(\widetilde{M}).$$
Then
$$\left\|\left[h_{-m},\, \Delta_u^{(-m+1, b)}\right]\right\|_2 \le \left\|\Delta_u^{(-m+1, b)}\right\|_2.$$

*Proof.* Every term in $H_{[-m+1, b]}$ touches site $-m$ solely through $P_{-m}$ (in $h_{-m+1} = P_{-m} X_{-m+1} P_{-m+2}$), and acts as the identity on site $-m-1$. Decompose $\Delta_u^{(-m+1, b)}$ along $P_{-m} \oplus Q_{-m}$:
- On the subspace $Q_{-m} = |1\rangle\langle 1|_{-m}$, the term $h_{-m+1} = P_{-m} X_{-m+1} P_{-m+2}$ vanishes identically, so $Q_{-m} H_{[-m+1, b]} = Q_{-m} H_{[-m+2, b]}$ and hence $Q_{-m} \Delta_u^{(-m+1, b)} = 0$!
- Therefore $\Delta_u^{(-m+1, b)} = P_{-m} A_0$, where $A_0$ commutes with $X_{-m}, P_{-m}, P_{-m-1}$ and satisfies $\|A_0\|_2 = \|\Delta_u^{(-m+1, b)}\|_2$.

Using $h_{-m} = P_{-m-1} X_{-m} P_{-m+1}$, $X_{-m} P_{-m} = Q_{-m} X_{-m}$, and the fact that $P_{-m-1}$ commutes with $A_0$ (even in the tight wrap-around case $L = b + m + 2$, where site $-m-1 \equiv b+1$ only appears in $H_{[-m+1, b]}$ as $P_{b+1}$, which still commutes with $A_0$!):
$$\left[h_{-m},\, P_{-m} A_0\right] = P_{-m-1} \Big( Q_{-m}\,(P_{-m+1} A_0)\,X_{-m} - P_{-m}\,(A_0 P_{-m+1})\,X_{-m} \Big).$$
Because $Q_{-m}$ and $P_{-m}$ are orthogonal subspaces and $\|P_{-m-1}\|_2 = \|P_{-m+1}\|_2 = \|X_{-m}\|_2 = 1$,
$$\left\|\left[h_{-m},\, P_{-m} A_0\right]\right\|_2 \le \max\big(\|P_{-m+1} A_0\|_2,\, \|A_0 P_{-m+1}\|_2\big) \le \|A_0\|_2 = \left\|\Delta_u^{(-m+1, b)}\right\|_2. \qquad \blacksquare$$

### Proposition 2.2 (Exact Single-Term PXP Truncation Bound, Independent of $k$)
Define
$$B_r(s) := \frac{4\,s^{r+1}}{(r+1)!} \qquad (r \ge 0,\; s \ge 0).$$
For every $r \ge 0$, every ring length $L \ge k + 2(r+1)$, and **every** superset of flip sites $J \subseteq \mathbb{Z}_L$ containing $[-r, k-1+r]$ (including $J = \mathbb{Z}_L$, $J = [-r_0, k-1+r_0]$ for any $r_0 > r$, and $J = [-r-1, k+r]$):
$$\left\|\tau_s^{(J)}(M) - \tau_s^{(r)}(M)\right\|_2 \le \sigma\,B_r(s).$$

*Proof.* First bound single-step left enlargements $f_m(s) := \sup_{b \ge k-1} \|\tau_s^{(-m, b)}(\widetilde{M}) - \tau_s^{(-m+1, b)}(\widetilde{M})\|_2$ for $m \ge 1$. By Duhamel's formula,
$$\tau_s^{(-m, b)}(\widetilde{M}) - \tau_s^{(-m+1, b)}(\widetilde{M}) = i \int_0^s \tau_{s-u}^{(-m, b)}\!\left(\left[h_{-m},\, \tau_u^{(-m+1, b)}(\widetilde{M})\right]\right) du.$$
- For $m = 1$: $\|[h_{-1}, \tau_u^{(0, b)}(\widetilde{M})]\|_2 \le 2\|h_{-1}\|_2 \|\widetilde{M}\|_2 \le 2\sigma$, giving $f_1(s) \le 2\sigma s$.
- For $m \ge 2$: $h_{-m}$ commutes with $H_{[-m+2, b]}$ (their only possible shared site $-m+1$ carries the diagonal projector $P_{-m+1}$ in both) and with $\widetilde{M}$, so $[h_{-m}, \tau_u^{(-m+2, b)}(\widetilde{M})] = 0$. Replacing $\tau_u^{(-m+1, b)}(\widetilde{M})$ by $\Delta_u^{(-m+1, b)}$ and applying Lemma 2.1 yields
  $$f_m(s) \le \int_0^s f_{m-1}(u)\,du \implies f_m(s) \le \frac{2\sigma\,s^m}{m!} \qquad \text{for all } m \ge 1.$$
By reflection symmetry, right enlargements satisfy $g_m(s) := \sup_{a \le 0} \|\tau_s^{(a, k-1+m)}(\widetilde{M}) - \tau_s^{(a, k-2+m)}(\widetilde{M})\|_2 \le 2\sigma s^m / m!$ for all $m \ge 1$.

Now let $H_J = H^{(r)} + H_{\text{ext}}$ with $H_{\text{ext}} = \sum_{j \in J \setminus [-r, k-1+r]} h_j$. Because $\tau_u^{(r)}(\widetilde{M})$ acts on sites $-r-1$ and $k+r$ solely through the diagonal projectors $P_{-r-1}, P_{k+r}$ and as the identity outside $[-r-1, k+r]$, **every** term $h_j \in H_{\text{ext}}$ commutes with $\tau_u^{(r)}(\widetilde{M})$ **except** possibly $h_{-r-1}$ and $h_{k+r}$! Therefore, by Duhamel's formula:
$$\tau_s^{(J)}(\widetilde{M}) - \tau_s^{(r)}(\widetilde{M}) = i \int_0^s \tau_{s-u}^{(J)}\!\left(\left[h_{-r-1}\mathbf{1}_{-r-1 \in J} + h_{k+r}\mathbf{1}_{k+r \in J},\, \tau_u^{(r)}(\widetilde{M})\right]\right) du.$$
For $r = 0$, each commutator has norm $\le 2\sigma$, yielding $\int_0^s 4\sigma\,du = 4\sigma s = \sigma B_0(s)$. For $r \ge 1$, Lemma 2.1 bounds $\|[h_{-r-1}, \tau_u^{(r)}(\widetilde{M})]\|_2 \le f_r(u) \le 2\sigma u^r/r!$ and $\|[h_{k+r}, \tau_u^{(r)}(\widetilde{M})]\|_2 \le g_r(u) \le 2\sigma u^r/r!$. Integrating over $u \in [0, s]$ gives
$$\left\|\tau_s^{(J)}(M) - \tau_s^{(r)}(M)\right\|_2 \le \int_0^s \frac{4\sigma\,u^r}{r!}\,du = \frac{4\sigma\,s^{r+1}}{(r+1)!} = \sigma\,B_r(s). \qquad \blacksquare$$

**Direct $r_{\text{calc}} \to r_0$ Transfer (No Double Counting):** When expectation values are computed at radius $r_{\text{calc}}$ and embedded into a core of radius $r_0 \ge r_{\text{calc}}$, Proposition 2.2 with $J = [-r_0, k-1+r_0]$ immediately gives:
$$\left|\langle I | \tau_s^{(r_0)}(M) | I \rangle - \langle I | \tau_s^{(r_{\text{calc}})}(M) | I \rangle\right| \le \begin{cases} 0, & r_0 = r_{\text{calc}}, \\ \sigma\,B_{r_{\text{calc}}}(s), & r_0 > r_{\text{calc}}. \end{cases}$$

---

## §3. Exact Overlap Product Expansion and Closed-Form Block-of-$W$ Tail Bound

Fix a core radius $r_0 \ge 0$, core width $W = k + 2(r_0 + 1)$, and $M \ge 1$ local blocks $B_1, \dots, B_M \subset \mathbb{Z}_L$ whose width-$W$ cores $K_i = [c_i - r_0 - 1,\, c_i + k + r_0]$ are pairwise disjoint on $\mathbb{Z}_L$ (requiring $L \ge MW$). Let $M_i$ on $B_i$ satisfy $0 \prec m_{\min} I \preceq M_i \preceq \Lambda I$ and $\sigma = (\Lambda - m_{\min})/2$, and suppose
$$0 < \langle I | \tau_s^{(r_0)}(M_i) | I \rangle \le q < 1 \qquad \text{for all } i = 1, \dots, M.$$
Set $b := \Lambda / q$.

### Theorem 3.1 (Closed-Form Block-of-$W$ Product Bound)
If $r_{\text{step}} := \frac{s}{r_0 + 2} < 1$ and $\rho_W := b^2\, r_{\text{step}}^W < 1$, then
$$\left\langle I \middle| \prod_{i=1}^M \tau_s(M_i) \middle| I \right\rangle \le (q + \varepsilon)^M, \qquad \varepsilon := \frac{b^2\,\sigma\,B_{r_0}(s)}{(1 - r_{\text{step}})(1 - \rho_W)}.$$

*Proof.* Set $j_* := \lfloor (L - W)/2 \rfloor \ge 0$. For each $i \in \{1, \dots, M\}$, write the finite telescoping decomposition
$$\tau_s(M_i) = A_{i, 0} + \sum_{j = 0}^{j_*} D_{i, j},$$
where $A_{i, 0} := \tau_s^{(r_0)}(M_i)$ (supported on core $K_i$), $D_{i, j} := \tau_s^{(r_0 + j + 1)}(M_i) - \tau_s^{(r_0 + j)}(M_i)$ for $0 \le j < j_*$ (supported on $[c_i - r_0 - j - 2,\, c_i + k + r_0 + j + 1]$), and $D_{i, j_*} := \tau_s(M_i) - \tau_s^{(r_0 + j_*)}(M_i)$ (supported on $\mathbb{Z}_L$). By Proposition 2.2, **every** increment satisfies the exact single-term bound
$$\|D_{i, j}\|_2 \le \sigma\,B_{r_0 + j}(s) \qquad (0 \le j \le j_*).$$
For $0 \le j < j_*$, the support of $D_{i, j}$ extends by exactly $j + 1$ sites to the left of $K_i$ and $j + 1$ sites to the right of $K_i$. Because all other cores $K_a$ ($a \ne i$) are pairwise disjoint intervals of width $W$, an interval of length $j + 1$ adjacent to $K_i$ can intersect at most $\lceil (j + 1)/W \rceil$ other cores on each side, hence at most $c_j := 2\lceil (j + 1)/W \rceil$ other cores in total! For the final jump $j = j_*$, there are $M - 1 \le (L - W)/W \le (2 j_* + 1)/W < 2\lceil (j_* + 1)/W \rceil = c_{j_*}$ other cores in total, so $D_{i, j}$ intersects at most $c_j$ other cores for **every** $0 \le j \le j_*$.

Now expand $\prod_{i=1}^M \tau_s(M_i)$ inductively (or via the standard subset-peeling expansion): in any product term where index $i$ selects either $A_{i,0}$ or $D_{i, j_i}$, let $U$ be the set of indices $a$ whose core $K_a$ is not intersected by any selected $D_{i, j_i}$ ($i \notin U$). Because $|I\rangle = \bigotimes_{x \in \mathbb{Z}_L} |I_x\rangle$ is a product state and the operators $A_{a,0}$ ($a \in U$) are supported on pairwise disjoint cores $K_a$ disjoint from all remaining factors, those $|U|$ expectations factor out completely, giving a factor $\le q^{|U|}$. Each remaining factor ($i \notin U$) has operator norm $\le \|A_{i,0}\|_2 \le \Lambda$ (if $A_{i,0}$ was chosen) or $\le \|D_{i, j_i}\|_2 \le \sigma B_{r_0 + j_i}(s)$ (if $D_{i, j_i}$ was chosen). Writing $\Lambda = b q$ and attributing each factor $b$ of an encroached core $K_a$ ($a$ intersected by at least one $D_{i, j_i}$) to a chosen $D_{i, j_i}$ that intersects $K_a$, each $D_{i, j}$ absorbs at most $c_j$ factors of $b$:
$$\left\langle I \middle| \prod_{i=1}^M \tau_s(M_i) \middle| I \right\rangle \le \sum_{S \subseteq \{1,\dots,M\}} q^{M - |S|} \prod_{i \in S} \left(\sum_{j=0}^{j_*} b^{c_j}\,\sigma\,B_{r_0 + j}(s)\right) = \left(q + \sum_{j=0}^{j_*} b^{2\lceil (j+1)/W \rceil}\,\sigma\,B_{r_0 + j}(s)\right)^M.$$
Finally, extend the sum to $j \ge 0$, partition $j = n W + u$ ($n \ge 0,\; 0 \le u \le W - 1$) so that $2\lceil (j+1)/W \rceil = 2(n+1)$ is constant on each block of $W$, and use the elementary factorial bound $(r_0 + 1 + j)! \ge (r_0 + 1)!\,(r_0 + 2)^j$, which implies $B_{r_0 + j}(s) \le B_{r_0}(s)\,r_{\text{step}}^j$:
$$\sum_{j=0}^{\infty} b^{2\lceil (j+1)/W \rceil}\,\sigma\,B_{r_0 + j}(s) \le \sigma\,B_{r_0}(s) \sum_{n=0}^{\infty} b^{2(n+1)} \sum_{u=0}^{W-1} r_{\text{step}}^{n W + u} \le \sigma\,B_{r_0}(s)\,b^2 \left(\sum_{u=0}^{\infty} r_{\text{step}}^u\right)\left(\sum_{n=0}^{\infty} (b^2 r_{\text{step}}^W)^n\right) = \varepsilon. \qquad \blacksquare$$

---

## §4. Exact Integer Matrix Certificates, Interpolation Constant, and Fixed-Point Arithmetic Budgets

### 4.1 Real $D$-Gauge Transformation
Define the single-site diagonal unitary $D = \bigotimes_{j} D_j$ with $D_j = \operatorname{diag}(1, i)$, so $D|s\rangle = i^{|s|}|s\rangle$. Because $D$ is a tensor product of single-site diagonal unitaries:
1. $D^\dagger (-i H) D$ is a **real skew-symmetric integer matrix** with nonzero entries $+1$ (on $0 \to 1$ flips) and $-1$ (on $1 \to 0$ flips). Hence $|v(s)\rangle := i^{|I|} D^\dagger e^{-isH}|I\rangle = e^{s (D^\dagger (-iH) D)} |I\rangle$ is strictly real.
2. For any real symmetric operator $M_{\text{real}}$ supported on $B_i$, the conjugated operator $M_i := D M_{\text{real}} D^\dagger$ has the **exact same support $B_i$**, the **exact same eigenvalues**, the **exact same parity-conjugation relation** $C_i M_i C_i = D(C_i M_{\text{real}} C_i)D^\dagger$ (since $D$ commutes with $C$), and the **exact same expectation value** $\langle \psi_+(s) | M_i | \psi_+(s) \rangle = \langle v(s) | M_{\text{real}} | v(s) \rangle$.
3. On a finite truncation $H^{(r_{\text{calc}})}$, the two exterior boundary bits $I_{-r_{\text{calc}}-1} = \text{lo}$ and $I_{k+r_{\text{calc}}} = \text{ro}$ commute with $H^{(r_{\text{calc}})}$, so fixing them in the basis and boundary rules of $h_{-r_{\text{calc}}}, h_{k-1+r_{\text{calc}}}$ is **exact** on the invariant subspace containing $|I\rangle$.

### 4.2 Exact Second-Derivative Interpolation Constant
Let $g(s) = \langle I | \tau_s^{(r_{\text{calc}})}(M) | I \rangle$ where $M$ acts on $[0, k-1]$ ($k \ge 2$) with spectral half-width $\sigma = (\Lambda - m_{\min})/2$. Then $|g''(s)| \le \|[H^{(r_{\text{calc}})}, [H^{(r_{\text{calc}})}, \widetilde{M}]]\|_2$. Counting non-commuting pairs $(\ell, j)$:
- Only $j \in [-1, k]$ fail to commute with $\widetilde{M}$:
  - $k - 2$ interior sites $j \in [1, k-2]$ leave support $\subseteq [0, k-1]$ ($\le k + 2$ choices of $\ell$);
  - $2$ edge sites $j \in \{0, k-1\}$ expand support by $1$ site ($\le k + 3$ choices of $\ell$);
  - $2$ boundary sites $j \in \{-1, k\}$ expand support by $2$ sites ($\le k + 4$ choices of $\ell$).
- Total pairs $\le (k-2)(k+2) + 2(k+3) + 2(k+4) = k^2 + 4k + 10$, and each double commutator has norm $\le 4\sigma$. Thus:
  $$|g''(s)| \le 4(k^2 + 4k + 10)\,\sigma,$$
  and on every cell $[s_0, s_1]$ of step size $h = s_1 - s_0$, linear interpolation guarantees
  $$\sup_{s \in [s_0, s_1]} g(s) \le \max(g(s_0), g(s_1)) + \frac{4(k^2 + 4k + 10)}{8}\,h^2\,\sigma, \qquad \inf_{s \in [s_0, s_1]} g(s) \ge \min(g(s_0), g(s_1)) - \frac{4(k^2 + 4k + 10)}{8}\,h^2\,\sigma.$$
Specifically, for $k=4, h=1/100, \sigma=1$ the bound is $0.0021 < 0.003$ (conservative $3/1000$ used in Theorem 1B); for $k=8, h=1/100, \sigma=1$ it is $424/80000 = 0.0053$; for $k=15, h=1/200, \sigma=1$ it is $1180/320000 = 0.0036875$.

### 4.3 Fixed-Point Taylor Propagation and Arithmetic Error Budgets
Every C++ certifier propagates $|v(s)\rangle$ solely in signed 64-bit fixed-point integers (`Q = 2^56` in `cert_universal.cpp`, `Q = 2^55` in `cert_periodic_k8.cpp`, `cert_highk_neel.cpp`, `cert_highk_mopt.cpp`) with `__int128` accumulators and hard runtime overflow aborts (`|acc| < MAX_ACC`, `|v| < 2Q`). For active chain length $N$, $\|H^{(r)}\|_2 \le N$, so each step of size $h$ with Taylor degree $D_T$ incurs:
- Taylor truncation error $\le (hN)^{D_T+1}/(D_T+1)! < 10^{-19}$ (in all four engines: $N \le 20, h=1/100, D_T=12 \implies 1.4\times 10^{-19}$; $N=30, h=1/100, D_T=15 \implies 2.1\times 10^{-22}$; $N=35, h=1/200, D_T=13 \implies 1.2\times 10^{-21}$; $N \le 38, h \le 1/100, D_T=16 \implies 2.1\times 10^{-22}$).
- Per-step $\ell_2$ rounding error $\le 25\sqrt{\dim}/Q$: even at our largest Hilbert space $\dim = 39{,}088{,}169$ ($N=38$, $Q=2^{55}$), over $360$ steps the total state error is $\|v_{\text{int}}/Q - v_{\text{exact}}\|_2 < 1.6 \times 10^{-9}$, yielding expectation-value error $|\langle \tilde v|M|\tilde v\rangle - \langle v|M|v\rangle| < 2.6 \times 10^{-8}$, comfortably below our exact rational arithmetic allowances (`10^{-7}` for unit-norm witnesses and `10^{-6}` for positive operators $M_i$).

### 4.4 Exact Integer Matrix Certificates
1. **4×4 Sylvester Certificate (`cert_universal.cpp`, `verify_universal.py`):** For $k = 4$ ($F_6 = 8$: 4 even, 4 odd states), integer witness $A \in \mathbb{Z}^{4\times 4}$ ($M_U = 1024$) defines parity-odd $O_{\text{real}} = \begin{pmatrix}0 & A/M_U \\ A^T/M_U & 0\end{pmatrix}$. Strict positivity of all 4 leading principal minors of $M_U^2 I_4 - A^T A$ in exact integer arithmetic certifies $\|O\|_2 = \|A/M_U\|_2 < 1$.
2. **Exact Integer Gershgorin Certificate (`cert_periodic_k8.cpp`, `cert_highk_neel.cpp`, `verify_periodic.py`):** For $k = 8$ ($m=27$ even, $n=28$ odd, $M_U = 2^{20}$) and $k = 15$ ($m=798$ even, $n=799$ odd, $M_U = 2^{25}$), computing $G = M_U^2 I_m - A A^T$ in exact integer arithmetic and verifying $G_{ii} > \sum_{j \ne i} |G_{ij}|$ for every $i = 1, \dots, m$ certifies $G \succ 0 \implies \|A/M_U\|_2 < 1$. (To handle rank-deficient reduced density blocks cleanly, the untrusted LAPACK `dgesdd_` oracle uses the full polar factor $P = U V^T$ without dropping small singular directions, ensuring $P P^T = I_m$ identically.)
3. **3-Step Exact `__int128` Positive-Operator Certificate (`cert_highk_mopt.cpp`):** Given symmetric integer matrix $Z \in \mathbb{Z}^{d \times d}$ ($M = Z/Q_M$, $Q_M = 2^{26}$) and approximate eigenvector frame $W \in \mathbb{Z}^{d \times d}$ ($V = W/Q_V$, $Q_V = 2^{26}$):
   - *Step 1 (Frame invertibility):* Compute exact $\delta_V = \|V^T V - I\|_\infty = \|W^T W - Q_V^2 I\|_\infty / Q_V^2$ in `__int128` and assert $\delta_V < 1/2$. Since $V^T V - I$ is symmetric, $(1 - \delta_V)\|x\|_2^2 \le \|Vx\|_2^2 \le (1 + \delta_V)\|x\|_2^2$.
   - *Step 2 (Exact spectral enclosure):* Compute exact $H = W^T Z W$ in `__int128` (with runtime check $|(ZW)_{ij}| < 2^{62}$) and exact Gershgorin bounds $h_{\min} = \min_i (H_{ii} - \sum_{j\ne i}|H_{ij}|) > 0$, $h_{\max} = \max_i (H_{ii} + \sum_{j\ne i}|H_{ij}|)$. Changing variables $y = Vx$ proves
     $$0 < m_{\min} := \frac{h_{\min}}{Q_M(Q_V^2 + d_{V,\text{num}})} \le \lambda_{\min}(M) \le \lambda_{\max}(M) \le \frac{h_{\max}}{Q_M(Q_V^2 - d_{V,\text{num}})} =: \Lambda.$$
   - *Step 3 (Exact parity-inversion certificate):* Compute exact $\eta_R = \|Z(CZC) - Q_M^2 I\|_\infty / Q_M^2 = \|M(CMC) - I\|_\infty$ in `__int128` and assert $\eta_R < 1$. Because $S := M^{1/2}(CMC)M^{1/2}$ is real symmetric positive definite and similar to $M(CMC) = M^{1/2} S M^{-1/2}$, $S - I$ has the exact same (real) eigenvalues as $R := M(CMC) - I$. Every eigenvalue $\mu$ of $R$ satisfies $|\mu| \le \|R\|_\infty = \eta_R$, hence $S = M^{1/2}(CMC)M^{1/2} \succeq (1 - \eta_R) I$, certifying $\alpha = 1 - \eta_R$!

---

## §5. Proof of Theorem 1 (Universal All-Basis-States Bounds on $(0, 5.10]$)

### §5.1 Proof of Theorem 1A ($t \in (0, 0.40]$, `short_time_cert.py`)
1. **3-Site Flippability Lemma and Cyclic Packing:** Call site $c \in \mathbb{Z}_L$ *flippable* in $I \in \mathcal{F}_L$ if $I_{c-1} = I_{c+1} = 0$. Every `1` site in $I$ is flippable by blockade, and if three consecutive sites $x, x+1, x+2$ are all `0`, then $x+1$ is flippable. Thus every 3 consecutive sites contain at least one flippable site. Picking flippable sites greedily with spacing $c_{i+1} - c_i \in \{9, 10, 11\}$ yields at least $M = \lfloor L / 11 \rfloor$ flippable centers at pairwise cyclic distance $\ge 9$ for every $L \ge 11$ (for $L < 11$, $\lfloor L/11\rfloor = 0$ and the bound is trivial). Each center carries a width-$9$ core ($k = 1, r_0 = 3, W = 1 + 2(3+1) = 9$).
2. **Exact Short-Time Gap:** At each flippable site $c$, take the parity-odd unit-norm witness $O_c = (-1)^{I_c + 1} Y_c$. Because $H$ is real symmetric and $O_c$ is purely imaginary Hermitian ($\overline{O_c} = -O_c$), the expectation $f(s) = \langle I | \tau_s(O_c) | I \rangle$ is an **odd** real-analytic function of $s$ ($f(0) = f''(0) = 0$) with $f'(0) = 2$. By Taylor's theorem, $f(s) \ge 2s - \frac{C_3}{6} s^3$ where $C_3 = \|[H, [H, [H, Y_0]]]\|_2$.
3. **Exact Integer Commutator Norm:** Letting $A_0 = -i Y_0$ (entries in $\{-1, 0, 1\}$), exact integer sparse algebra on $N = 11$ sites (`short_time_cert.py`) certifies $[h_{\pm 5}, A_2] = 0$ and that $A_2$ acts trivially on the two boundary sites $\pm 5$ (so $A_3$ is supported strictly inside $[-4, 4]$, identical on every ring $L \ge 11$), with exact integer norms $\|A_3\|_1 = 48$ and $\|A_3^2\|_1 = 1508 \implies C_3 \le \lceil\sqrt{1508}\rceil = 39$.
4. **Exact Rational Combination on $s \in (0, 1/5]$ ($t \in (0, 0.40]$):** Taking $\lambda(s) = \frac{3}{2} s$, Proposition 2.2 gives $B_3(s) = s^4/6 \le s/750$, so $\delta(s) - B_3(s) \ge \frac{652}{375} s$, $b(s) \le 2$, and Theorem 3.1 gives $\varepsilon(s) \le \frac{1}{115} s^2$. Exact `Fraction` arithmetic yields
   $$\frac{(q(s) + \varepsilon(s))^2}{1 - \lambda(s)^2} \le 1 - \frac{2213826459}{3306250000}\,t^2 < 1 - \frac{33}{50}\,t^2,$$
   proving $F_I(t) \le \left(1 - \frac{33}{50}\,t^2\right)^{\lfloor L/11 \rfloor}$ for all $t \in (0, 0.40]$ and all $I \in \mathcal{F}_L$. $\blacksquare$

### §5.2 Proof of Theorem 1B ($t \in [0.40, 5.10]$, `cert_universal.cpp` + `verify_universal.py`)
Fix test block width $k = 4$ and pack $M = \lfloor L / 28 \rfloor$ disjoint width-$28$ cores ($r_0 = 11$) at arbitrary evenly spaced centers $c_i = 28(i - 1)$ (trivial for $L < 28$; for $L \ge 28$, every patch of width $\le 22$ embeds without self-overlap). On each of the 235 continuous half-time cells $[m/100, (m+1)/100]$ ($m = 20, \dots, 254$, covering $t \in [0.40, 5.10]$):
- `cert_universal.cpp` performs a complete adaptive branch-and-bound over all blockade-allowed local patches of $I$ around $[0, 3]$ starting at $r = 6$ (width 18: 16 active sites + 2 boundary bits). Any patch whose certified full-Hamiltonian gap $\delta = \min(E_0, E_1) - 10^{-7} - 0.003 - B_r((m+1)/100)$ falls below the target threshold is branched into all blockade-allowed extensions at $r = 7$ (width 20), and if needed $r = 8$ (width 22).
- Across all 235 cells, the complete leaf count is **779,927** ($r=6$) + **51,054** ($r=7$) + **12,349** ($r=8$) = **843,330 certified leaves** and **0 uncertified leaves**, with global minimum certified gap $\delta \ge 0.055003450$ (bottleneck at $m = 250$, $t \in [5.00, 5.02]$, $r = 7$, patch `10101010000101001010`, $\delta = 0.055066573$).
- `verify_universal.py` independently audits all 235 worst-case $4\times 4$ integer witness matrices by exact integer Sylvester's criterion and evaluates Theorem 3.1 in exact `Fraction` arithmetic at uniform core radius $r_0 = 11$ ($W = 28$), certifying $\max_m \text{val}_m = 0.997104824 < 0.99711$, hence
  $$\sup_{0.40 \le t \le 5.10} F_I(t) \le (0.99711)^{\lfloor L/28\rfloor} \qquad (\gamma \ge 1.035 \times 10^{-4}). \qquad \blacksquare$$

---

## §6. Proof of Theorems 2 & 3 (Periodic Seeds of Period $p \le 10$ on $t \in [2, 7]$)

### §6.1 Exhaustive Orbit Enumeration ($p \le 10$)
Enumerating all primitive blockade-allowed binary words of minimal period $p \in \{1, \dots, 10\}$ yields exactly **36 cyclic equivalence classes** and **34 dihedral equivalence classes** (the reflection symmetry $F_{R(I)}(t) = F_I(t)$ identifies the single chiral pair at $p = 9$ and the single chiral pair at $p = 10$; all orbits for $p \le 8$ are achiral):

| Period $p$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | **Total ($p \le 10$)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Cyclic orbits | 1 | 1 | 1 | 1 | 2 | 2 | 4 | 5 | 8 | 11 | **36** |
| Dihedral orbits | 1 | 1 | 1 | 1 | 2 | 2 | 4 | 5 | 7 | 10 | **34** |

For a motif of period $p$ and core width $W = k + 2(r_0 + 1)$, placing identical copies of the certified operator at spacing $d = p \lceil W / p \rceil$ yields $M = \lfloor L / d \rfloor$ pairwise disjoint identical cores on every ring $L$ with $p \mid L$.

### §6.2 Three-Tier Certification Architecture
1. **Tier 1 (`cert_periodic_k8.cpp`, $k = 8, r_{\text{calc}} = 11, N = 30, h = 1/100$):** Certifies all 34 dihedral motifs across all 250 continuous cells $m = 100, \dots, 349$ ($t \in [2, 7]$; 8,500 cell certificates total) using $27 \times 28$ integer witnesses ($M_U = 2^{20}$) audited via exact integer Gershgorin diagonal dominance. Tier 1 alone certifies $\gamma_w \ge 0.01531 > 0.01401$ for **30 of the 33 non-Néel orbits** (including **all 22 new $p = 8, 9, 10$ orbits**), isolating only 4 motifs with revival windows below $0.015$: `01` ($s \in [2.23, 2.57]$), `00001` ($s \in [2.57, 2.79]$), `0001001` ($s \in [2.94, 3.20]$), and `001` ($s \in [1.69, 1.87] \cup [3.35, 3.50]$).
2. **Tier 2A (`cert_highk_neel.cpp`, $k = 15, r_{\text{calc}} = 10, N = 35, \text{lo}=1, \text{ro}=1, \dim = 9{,}227{,}465, h = 1/200$):** Upgrades the Néel revival window $s \in [2.22, 2.58]$ (72 fine cells) with $798 \times 799$ integer witnesses ($M_U = 2^{25}$, worst-case matrix independently verified by exact integer Gershgorin with minimum diagonal dominance margin `2,241,126,059,491`). At the global bottleneck $m = 479$ ($s \in [2.395, 2.400]$, $t \in [4.79, 4.80]$), direct $r_0 = r_{\text{calc}} = 10$ embedding ($W = 37, d = 38$) certifies $\text{val} = 0.835762$ and **$\gamma_{\text{Néel}} = 0.0047214$**.
3. **Tier 2B (`cert_highk_mopt.cpp`, Capped Fuchs–Caves Positive Operators, $h = 1/200$):** Upgrades the remaining three slow non-Néel revival windows using 3-step exact `__int128` positive-operator certificates:
   - `00001` ($p = 5$, $s \in [2.57, 2.79]$): $k = 10, r_{\text{calc}} = 10, \dim = 1{,}346{,}269$, $\gamma = 0.0144617 > 0.01401$.
   - `0010010` (`0001001`, $p = 7$, $s \in [2.94, 3.20]$): $k = 14, r_{\text{calc}} = 11, \dim = 24{,}157{,}817$, $\gamma = 0.0151040 > 0.01401$.
   - `001` (`100`, $p = 3$): Window 1 ($s \in [1.67, 1.89]$, $k = 12, r_{\text{calc}} = 9, \dim = 1{,}346{,}269$, pushing the entire $Z_3$ first revival above $0.0150$), Window 2 ($s \in [3.35, 3.50]$, $k = 13, r_{\text{calc}} = 11, \dim = 9{,}227{,}465$), and Window 2 endcap ($s \in [3.45, 3.50]$, $k = 14, r_{\text{calc}} = 12, N = 38, \text{lo}=1, \text{ro}=1, \dim = 39{,}088{,}169$), certifying $\gamma \ge 0.0124203$ on full $t \in [2, 7]$ and $\gamma > 0.01401$ across all of $t \in [2, 6.93]$.

### §6.3 Complete Verified Rate Table Across All 34 Dihedral Orbits ($p \le 10$, $t \in [2, 7]$)

| $p$ | Canonical Motif | Worst $m$ | $s_{\text{hi}}$ | Certified $\gamma_w$ | $r_0$ | $W$ | $d$ | Exact $\text{val}$ | Status vs $\gamma_{\text{Néel}}^{\text{true}} = 0.01401$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| 1 | `0` | 320 | 3.21 | `0.0220019` | 13 | 36 | 36 | `0.452907` | Strictly $> 0.01401$ |
| 2 | `01` (Néel) | 239 | 2.40 | **`0.0047214`** | 10 | 37 | 38 | `0.835762` | **Global bottleneck (Néel)** |
| 3 | `001` ($Z_3$) | 349 | 3.50 | **`0.0124203`** | 16 | 48 | 48 | `0.550916` | $> 0.01401$ on $[2, 6.93]$; $\ge 0.01242$ on $[2, 7]$ |
| 4 | `0001` | 287 | 2.88 | `0.0303044` | 13 | 36 | 36 | `0.335894` | Strictly $> 0.01401$ |
| 5 | `00001` | 256 | 2.57 | `0.0144617` | 12 | 34 | 35 | `0.602805` | Strictly $> 0.01401$ |
| 5 | `00101` | 277 | 2.78 | `0.0405918` | 15 | 40 | 40 | `0.197174` | Strictly $> 0.01401$ |
| 6 | `000001` | 349 | 3.50 | `0.0181916` | 13 | 36 | 36 | `0.519496` | Strictly $> 0.01401$ |
| 6 | `000101` | 349 | 3.50 | `0.0195658` | 13 | 36 | 36 | `0.494421` | Strictly $> 0.01401$ |
| 7 | `0000001` | 307 | 3.08 | `0.0330195` | 16 | 42 | 42 | `0.249869` | Strictly $> 0.01401$ |
| 7 | `0000101` | 262 | 2.63 | `0.0153186` | 12 | 34 | 35 | `0.584996` | Strictly $> 0.01401$ |
| 7 | `0001001` | 306 | 3.07 | `0.0151040` | 13 | 42 | 42 | `0.530271` | Strictly $> 0.01401$ |
| 7 | `0010101` | 263 | 2.64 | `0.0393564` | 12 | 34 | 35 | `0.252215` | Strictly $> 0.01401$ |
| 8 | `00000001` | 349 | 3.50 | `0.0347748` | 15 | 40 | 40 | `0.248828` | Strictly $> 0.01401$ |
| 8 | `00000101` | 349 | 3.50 | `0.0283658` | 15 | 40 | 40 | `0.321541` | Strictly $> 0.01401$ |
| 8 | `00001001` | 272 | 2.73 | `0.0284009` | 11 | 32 | 32 | `0.402995` | Strictly $> 0.01401$ |
| 8 | `00010101` | 249 | 2.50 | `0.0330009` | 11 | 32 | 32 | `0.347834` | Strictly $> 0.01401$ |
| 8 | `00100101` | 349 | 3.50 | `0.0473794` | 15 | 40 | 40 | `0.150292` | Strictly $> 0.01401$ |
| 9 | `000000001` | 318 | 3.19 | `0.0360259` | 13 | 36 | 36 | `0.273369` | Strictly $> 0.01401$ |
| 9 | `000000101` | 349 | 3.50 | `0.0492927` | 17 | 44 | 45 | `0.108808` | Strictly $> 0.01401$ |
| 9 | `000001001` | 324 | 3.25 | `0.0341239` | 13 | 36 | 36 | `0.292742` | Strictly $> 0.01401$ |
| 9 | `000010001` | 262 | 2.63 | `0.0332110` | 13 | 36 | 36 | `0.302524` | Strictly $> 0.01401$ |
| 9 | `000010101` | 258 | 2.59 | `0.0181966` | 13 | 36 | 36 | `0.519402` | Strictly $> 0.01401$ |
| 9 | `000100101` | 349 | 3.50 | `0.0508419` | 17 | 44 | 45 | `0.101481` | Strictly $> 0.01401$ |
| 9 | `001010101` | 256 | 2.57 | `0.0371956` | 13 | 36 | 36 | `0.262097` | Strictly $> 0.01401$ |
| 10 | `0000000001` | 349 | 3.50 | `0.0301080` | 15 | 40 | 40 | `0.299896` | Strictly $> 0.01401$ |
| 10 | `0000000101` | 264 | 2.65 | `0.0321106` | 15 | 40 | 40 | `0.276810` | Strictly $> 0.01401$ |
| 10 | `0000001001` | 294 | 2.95 | `0.0382705` | 15 | 40 | 40 | `0.216358` | Strictly $> 0.01401$ |
| 10 | `0000010001` | 349 | 3.50 | `0.0299356` | 15 | 40 | 40 | `0.301971` | Strictly $> 0.01401$ |
| 10 | `0000010101` | 349 | 3.50 | `0.0383158` | 15 | 40 | 40 | `0.215967` | Strictly $> 0.01401$ |
| 10 | `0000100101` | 270 | 2.71 | `0.0247847` | 15 | 40 | 40 | `0.371061` | Strictly $> 0.01401$ |
| 10 | `0001000101` | 299 | 3.00 | `0.0454761` | 15 | 40 | 40 | `0.162181` | Strictly $> 0.01401$ |
| 10 | `0001001001` | 328 | 3.29 | `0.0292774` | 15 | 40 | 40 | `0.310026` | Strictly $> 0.01401$ |
| 10 | `0001010101` | 250 | 2.51 | `0.0265162` | 15 | 40 | 40 | `0.346231` | Strictly $> 0.01401$ |
| 10 | `0010010101` | 198 | 1.99 | `0.0459286` | 15 | 40 | 40 | `0.159272` | Strictly $> 0.01401$ |

### §6.4 Exact All-$L$ Verification
`verify_all.py` certifies every bound in 100% exact `fractions.Fraction` arithmetic, including exact rational Taylor upper bounds `exp_upper_frac(x)` for $\text{val}\cdot e^{\gamma d} \le 1$ and exact rational finite-horizon verification of single-floor formulas $(1 - c)^{\lfloor L/D \rfloor}$ across all integers $L \ge 1$ with $p \mid L$.

---

## §7. Independent Reproducibility

All C++17 certifiers, raw integer certificate files in `data/`, and the master exact-rational Python audit script `verify_all.py` are self-contained and require no external dependencies beyond `clang++` (with Apple Accelerate or OpenBLAS/LAPACK for the untrusted oracle only) and standard Python 3 (`fractions`, `csv`, `struct`, `numpy` for exact int64 matrix multiplication of the $798 \times 799$ Néel witness). Run `python3 verify_all.py` to independently audit all theorems in ~5 seconds, or `./run_all.sh` to regenerate every certificate from scratch.
