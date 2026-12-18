# Strengthened Rigorous Floquet Prethermalization Bounds under Multiple Conservation Laws (`PC-005161`)

## Executive Summary and Answer

**Answer: Affirmative.** Additional independent conserved or quasi-conserved extensive local charges rigorously strengthen the Floquet prethermalization bound—increasing the exponential decay rate of the stroboscopic effective-energy drift per site and raising the guaranteed prethermalization time to a parametrically higher power—**uniformly in the system size $N$ at the exact same drive frequency $\Omega$, locality $k$, and local interaction norm $\Lambda$**, in genuinely interacting, non-integrable lattice systems that absorb energy.

Specifically, we identify a broad, algebraically characterized **Active-Support Charge-Constrained Class** realized concretely by three physical families of closed quantum lattice systems with finite local Hilbert spaces:
1. **Class I ($M$-Sublattice $U(1)^M$ Conservation, $M \ge 2$)**: A $k$-local periodic Hamiltonian $H(t)$ on a lattice partitioned into $M$ sublattices $\Gamma = \bigsqcup_{a=1}^M \Gamma_a$, strictly conserving $M$ independent extensive commuting charges $Q_a = \sum_{i \in \Gamma_a} q_i$ (with non-degenerate local charge operators $q_i$, e.g. $q_i = \sigma_i^z$ on qubits or $S_i^z$ on spin-$s$). Conservation of $(Q_1, \dots, Q_M)$ algebraically forces every *rainbow* interaction term $h_X(t)$ ($|X \cap \Gamma_a| \le 1$ for all $a$; for $k=2$, **every** inter-sublattice bond) into the local Abelian charge-diagonal algebra $\mathcal{D}_X$, without decoupling the sublattices or introducing trivial commuting fields.
2. **Class II ($M$-Multipole Conservation, $M \ge 2$)**: A 1D $k$-local periodic Hamiltonian ($k \ge M+1$) strictly conserving $M$ independent multipole moments $Q_r = \sum_{x=1}^N x^r q_x$ ($r = 0, 1, \dots, M-1$). By Vandermonde full-column-rank invertibility, every term $h_X(t)$ with $|X| \le M$ (and hence every term of diameter $\mathrm{diam}(X) \le M - 1$) is algebraically forced into $\mathcal{D}_X$.
3. **Class III (Quasi-Conserved Charges)**: Perturbations of Classes I and II by arbitrary $k$-local periodic charge-violating terms $W(t)$ of local norm $\Lambda_W \le \eta \Lambda$, demonstrating quantitative stability when $Q_1, \dots, Q_M$ are only quasi-conserved.

Under these charge and drive hypotheses, every Hamiltonian in the class automatically admits a charge-enforced decomposition $H(t) = D(t) + K(t)$ with $D(t)$ taking values in the Abelian local charge algebra $\mathcal{D}$ ($\|D(t)\|_{\mathrm{loc}} \le \Lambda_D \le \Lambda$) and off-diagonal local norm $\|K(t)\|_{\mathrm{loc}} \le \Lambda_K = \epsilon \Lambda$, where $\epsilon \in (0, 1]$ is strictly bounded in terms of $M$ by the conservation laws alone:
- Uniform $k=2$ couplings across $M$ sublattices: $\epsilon = 1/M$;
- Power-law $k=2$ envelope $\|h_{\{i,j\}}(t)\| \le J_0 |i-j|^{-\alpha}$ ($\alpha > 1$): $\epsilon \le M^{-\alpha}$;
- Exponentially decaying $k=2$ envelope $\|h_{\{i,j\}}(t)\| \le J_0 e^{-\mu |i-j|}$ ($\mu > 0$, fixed $\Lambda$ independent of $M$ and $N$): $\epsilon \le \frac{e^{-\mu(M-1)}(1-e^{-\mu})}{1-e^{-\mu M}} \le e^{-\mu(M-1)}$;
- $M$-multipole conservation with exponential diameter envelope: $\epsilon \le C_{\mathrm{env}} e^{-\mu M}$.

Introducing a **two-parameter active-support potential norm** $\|Z\|_{\kappa, \mu}$ that weights total support $|S|$ and non-diagonal (*active*) support $|A| \subset S$ separately, we execute a uniform-shrinking iterative rotating-frame renormalization (in the framework of Abanin–De Roeck–Ho–Huveneers) with **no logarithmic losses**, proving **Theorem 1**: for every $\epsilon \in (0, 1]$, at the exact same $(\Omega, \Lambda, k)$ and uniformly in $N$, there exists a quasilocal effective Hamiltonian $H_{\mathrm{eff}}$ satisfying $\frac{1}{N}\|H_{\mathrm{eff}} - H_0\| = \mathcal{O}(k \Lambda^2 / \Omega)$ and, for all stroboscopic times $t = mT$ ($m \in \mathbb{N}$),
$$\frac{1}{N}\left\| U^\dagger(mT) H_{\mathrm{eff}} U(mT) - H_{\mathrm{eff}} \right\| \le C_{\mathrm{drift}} \, k \Lambda^2 (mT) \, \exp\!\left(-c(\epsilon)\,\frac{\Omega}{\Lambda}\right),$$
with an explicit rigorous exponent
$$c(\epsilon) = \frac{7}{32\pi e \, k \, H_*(\epsilon, C_0)} = \frac{7}{32\pi e \, k} \ln\!\left(\frac{1}{\epsilon}\right)\big(1 - o(1)\big) \qquad (\epsilon \to 0^+).$$
Compared with the charge-agnostic baseline exponent $c_{\mathrm{MKS}} = \frac{\ln 2}{16\pi k}$ of Mori–Kuwahara–Saito (2016) (reviewed in Ho–Mori–Abanin–Dalla Torre, arXiv:2212.00041, Theorem 1), the ratio $c(\epsilon)/c_{\mathrm{MKS}} = \frac{7}{2 e \ln 2 \, H_*(\epsilon, C_0)}$ grows unboundedly as
$$\frac{c(\epsilon)}{c_{\mathrm{MKS}}} \sim \frac{7}{2 e \ln 2} \ln\!\left(\frac{1}{\epsilon}\right) \approx 1.8576 \ln\!\left(\frac{1}{\epsilon}\right) \qquad (\epsilon \to 0^+),$$
**strictly exceeding the MKS constant ($c(\epsilon) > c_{\mathrm{MKS}}$) specifically for $\epsilon < \epsilon_{\mathrm{crit}}$, where $\epsilon_{\mathrm{crit}} \approx 3.42 \times 10^{-3}$ for general time-dependent $D(t)$ ($C_0 = 2$) and $\epsilon_{\mathrm{crit}} \approx 6.85 \times 10^{-3}$ for static $D$ ($C_0 = 1$)** (in our verified table, for $C_0 = 2$ the ratio is $0.1166$ at $\epsilon = 0.1$ and $0.5830$ at $\epsilon = 0.01$, crossing $1$ below $3.42 \times 10^{-3}$ and reaching $1.6468$ at $\epsilon = 10^{-3}$, $8.0188$ at $\epsilon = 10^{-6}$, and $27.5644$ at $\epsilon = 10^{-12}$; for $C_0 = 1$, $0.2029$ at $\epsilon = 0.1$, $0.8370$ at $\epsilon = 0.01$, and $2.0876$ at $\epsilon = 10^{-3}$). In this small-$\epsilon$ (large-$M$) regime, Theorem 1 yields:
- **Logarithmic-in-$M$ exponent boost** $c(M) = \Theta\!\left(\frac{\ln M}{k}\right)$ for uniform $M$-sublattice couplings ($\epsilon = 1/M$) and $c(M) = \Theta\!\left(\frac{\alpha \ln M}{k}\right)$ for power-law interactions ($\epsilon \le M^{-\alpha}$);
- **Linear-in-$M$ exponent boost** $c(M) = \Theta\!\left(\frac{\mu M}{k}\right)$—raising the guaranteed prethermalization time $\tau_*^{(M)} \sim \Lambda^{-1} \exp(c(M)\Omega/\Lambda)$ to the $\Theta(\mu M)$-th power of the charge-agnostic MKS bound—for exponentially decaying interactions in both $M$-sublattice ($k=2$) and $M$-multipole classes, at the **exact same** $\Omega$, $\Lambda$, $k$, and interaction envelope.

Because $c(\epsilon)/c_{\mathrm{MKS}} \to \infty$ as $\epsilon \to 0^+$, our rigorous upper bound improves parametrically on the charge-agnostic MKS upper bound [1, 2] for all $\epsilon < \epsilon_{\mathrm{crit}}$ (we compare upper bounds only and do not establish a lower bound on actual heating rates of generic unconstrained systems). In Section 1.3 we also provide a precise comparison with De Roeck–Verreet [8] (`arXiv:1911.01998`), which treats weak perturbations of commuting Hamiltonians at intermediate frequency. We also prove genuine energy absorption and non-integrability in concrete $k=2$ (Class I) and $k=4$ (Class II) qubit models and verify every algebraic lemma, analytic induction step, and exact Floquet diagonalization (ED) benchmark in `verify_all.py`.

---

## 1. Precise Setup, Baseline Bound, and Anti-Triviality Criteria

### 1.1 Lattice Model and Exact Baseline Definition

Following Ho–Mori–Abanin–Dalla Torre [1] (Section 2, Eqs. (1)–(2)) and Mori–Kuwahara–Saito [2] (Eqs. (6)–(7)), let $\Gamma$ be a finite lattice of $N = |\Gamma|$ sites with finite-dimensional local Hilbert spaces $\mathcal{H}_i$ ($2 \le \dim \mathcal{H}_i < \infty$) and total Hilbert space $\mathcal{H} = \bigotimes_{i \in \Gamma} \mathcal{H}_i$. Consider a $T$-periodic $k$-local Hermitian Hamiltonian ($k \ge 2$, $T = 2\pi/\Omega$, $H(t+T) = H(t)$):
$$H(t) = \sum_{X \subset \Gamma:\, |X| \le k} h_X(t), \qquad H_0 := \frac{1}{T} \int_0^T H(t)\,dt,$$
where each $t \mapsto h_X(t) = h_X(t)^\dagger \in \mathcal{B}_X$ is measurable (or piecewise continuous) and acts nontrivially only on $X \subset \Gamma$. Here $\mathcal{B}_S$ denotes the algebra of operators supported on $S \subset \Gamma$ (identifying $O_S$ with $O_S \otimes I_{\Gamma \setminus S}$), and $\|\cdot\|$ denotes the standard operator norm.

The **local interaction norm** $\Lambda$ is defined verbatim as in [1, Eq. (2)] and [2, Eq. (7)]:
$$\Lambda := \sup_{t \in [0, T]} \max_{i \in \Gamma} \sum_{\substack{X \subset \Gamma:\, |X| \le k \\ i \in X}} \|h_X(t)\|. \tag{1.1}$$
Let $U(t) = \mathcal{T}\exp\!\left(-i \int_0^t H(s)\,ds\right)$ be the unitary time-evolution operator solving $i \partial_t U(t) = H(t) U(t)$ with $U(0) = I$.

**Charge-Agnostic Baseline ([1, Theorem 1], [2, Theorem]).** For arbitrary $k$-local $H(t)$ with local norm $\Lambda$ and $T < 1/(8 k \Lambda)$ (i.e., $\Omega > 16\pi k \Lambda$), the truncated Floquet-Magnus Hamiltonian $H_F^{(n_0)}$ at order $n_0 = \lfloor \frac{1}{8 k \Lambda T} - 1 \rfloor = \lfloor \frac{\Omega}{16\pi k \Lambda} - 1 \rfloor$ satisfies $\frac{1}{N}\|H_F^{(n_0)} - H_0\| = \mathcal{O}(k \Lambda^2 / \Omega)$ and, for all stroboscopic times $t = mT$ ($m \in \mathbb{N}$) and all initial states $|\psi(0)\rangle$,
$$\frac{1}{N}\left\| U^\dagger(mT) H_F^{(n_0)} U(mT) - H_F^{(n_0)} \right\| \le 16 k \Lambda^2 (mT) \, 2^{-n_0} \le 32 k \Lambda^2 (mT) \exp\!\left(-c_{\mathrm{MKS}} \frac{\Omega}{\Lambda}\right), \tag{1.2}$$
with baseline exponent
$$c_{\mathrm{MKS}} := \frac{\ln 2}{16\pi k}. \tag{1.3}$$
The iterative rotating-frame method of Abanin–De Roeck–Ho–Huveneers [4, 5] yields an analogous exponential (in 1D strict-range [5]) or quasi-exponential (in general $d$D [4]) bound with $O(1/k)$ exponent.

### 1.2 Anti-Triviality Safeguards

To ensure that any strengthening at fixed $(\Omega, \Lambda)$ is mathematically genuine rather than an artifact of rescaling or integrability, our constructions explicitly enforce all five safeguards:
1. **No hidden $O(\Omega)$ terms**: Every term in $H(t)$ is included in the local norm $\Lambda$ in (1.1), with $\Omega \gg \Lambda$.
2. **No trivial commuting fields**: We never inflate $\Lambda$ by adding $\sum_a \mu_a Q_a$ terms that commute with $H(t)$ (every term in our concrete models is a genuine interaction or has zero projection onto $\mathrm{span}\{Q_1, \dots, Q_M\}$).
3. **No super-site grouping**: Our concrete spin models have a single qubit ($\dim \mathcal{H}_i = 2$) per lattice site.
4. **No frequency rescaling**: The fundamental period of $H(t)$ is strictly $T = 2\pi/\Omega$ with $O(\Lambda)$ first-harmonic drive components.
5. **Genuine interacting energy absorption**: All sublattices/degrees of freedom are strongly coupled by non-commuting interactions, the spectrum is non-integrable (Wigner-Dyson level repulsion within joint charge sectors), the static energy bandwidth scales extensively as $\Theta(N\Lambda)$, and the system genuinely absorbs energy from the drive (strictly positive heating and Fermi's golden rule spectral weight).

### 1.3 Relation to De Roeck–Verreet (`arXiv:1911.01998`)

De Roeck and Verreet [8] (*Very slow heating for weakly driven quantum many-body systems*, `arXiv:1911.01998`) rigorously study static and periodically driven spin Hamiltonians of the form $H(t) = H^0(t) + g W(t)$ where $H^0(t) = \sum_{\alpha=1}^q J_\alpha(t) N^{(\alpha)}$ is a linear combination of $q$ sums of mutually commuting, finite-range, **integer-spectrum** local operators $N_i^{(\alpha)}$ whose period-averaged couplings $\bar{\mathbf{J}} = \frac{1}{T}\int_0^T \mathbf{J}(t)\,dt$ satisfy a **Diophantine non-resonance condition** $\inf_{n \in \mathbb{Z}} |T \mathbf{m}\cdot\bar{\mathbf{J}} - 2\pi n| \ge x / |\mathbf{m}|^\tau$ ($\forall \mathbf{m} \in \mathbb{Z}^q$) at **intermediate (fixed) frequency** $\Omega = 2\pi/T = O(|\bar{\mathbf{J}}|)$ as the perturbation $g \to 0$. Their Theorem 2 constructs a $T$-periodic unitary frame change $\hat{Y}(t)$ reducing $H(t)$ to $H^0(t) + \hat{D}(t) + \hat{V}(t)$ with $[N^{(\alpha)}, \hat{D}(t)] = 0$ and a **stretched-exponential** remainder $\|\hat{V}(t)\|_\kappa \le g \exp(-c [g T (1 + 1/x)]^{-1/p})$ for $p > q + \tau + 1$ (e.g., $p = 3 + \delta$ already for $q = 1$, growing with $q$), thereby proving quasi-conservation of the dressed operators $\hat{N}^{(\alpha)}(t)$ up to stretched-exponential time while explicitly noting that their intermediate-frequency scheme does **not** yield a time-independent effective Floquet Hamiltonian $H_{\mathrm{eff}}$ (since $\hat{D}(t)$ remains time-dependent and generically non-commuting across times).

Relative to De Roeck and Verreet [8], four specific components of our analysis are new:
1. **High-frequency regime and time-independent effective Hamiltonian $H_{\mathrm{eff}}$:** Theorem 1 works in the high-frequency regime $\Omega \gg k\Lambda$ and constructs an explicit **time-independent quasilocal effective Hamiltonian $H_{\mathrm{eff}}$** (close to $H_0$ to $\mathcal{O}(k\Lambda^2/\Omega)$) controlling stroboscopic effective-energy drift and local-observable evolution (5.4), rather than only dressed-charge quasi-conservation under a time-dependent $\hat{D}(t)$.
2. **Arbitrary time-dependent commuting part $D(t)$ with no Diophantine or integer-spectrum hypothesis:** Our diagonal part $D(t) = \sum_{|Y|\le k} d_Y(t) \in \mathcal{D}$ may have arbitrarily many independent, spatially disordered, continuous, or time-dependent commuting couplings $d_Y(t)$ without decomposing into $q$ integer-spectrum charges or assuming Diophantine non-resonance of $\bar{\mathbf{J}}$ (eliminating $D_{\mathrm{osc}}(t)$ exactly in Step 0 and controlling commutators via the two-parameter active-support norm $\|Z\|_{\kappa,\mu}$ avoids all small-divisor losses).
3. **Pure exponential $\ln(1/\epsilon)\,\frac{\Omega}{k\Lambda}$ exponent (no stretched-exponential degradation):** Instead of a stretched-exponential scaling $\exp(-c [g T (1+1/x)]^{-1/p})$ with $p > q + \tau + 1$ degrading as the number of distinct diagonal couplings grows, Theorem 1 and Proposition 2 prove a **pure exponential** bound $\exp(-c(\epsilon)\Omega/\Lambda)$ whose exponent grows jointly as $\frac{7}{32\pi e}\ln(1/\epsilon)\frac{\Omega}{k\Lambda}$ with zero $1/p$ loss and uniformly in the number of charges $M$.
4. **Symmetry-forced classes (Lemma 1 and Classes I–III):** Whereas [8] takes weak perturbation of a commuting Hamiltonian as an input hypothesis, Lemma 1 derives the decomposition $H(t) = D(t) + K(t)$ with explicit $\epsilon(M)$ bounds ($1/M$, $M^{-\alpha}$, $e^{-\mu(M-1)}$) **algebraically from global conservation of $M$ independent extensive charges** ($M$-sublattice $U(1)^M$ rainbow forcing in Class I, $M$-multipole Vandermonde forcing in Class II, and quasi-conserved stability in Class III) at fixed $(\Omega, \Lambda, k)$.

---

## 2. Charge and Drive Hypotheses and Algebraic Charge-Forcing Lemmas

### 2.1 Local Commuting Charge Algebra and Active-Support Subalgebras

On each lattice site $i \in \Gamma$, fix a local Hermitian charge density $q_i \in \mathcal{B}(\mathcal{H}_i)$ whose eigenvalues $\{\lambda_i(\alpha)\}_{\alpha=1}^{\dim \mathcal{H}_i}$ are **non-degenerate** (for example, $q_i = \sigma_i^z$ on qubits, $q_i = S_i^z$ on spin-$s$, or $q_i = n_i = c_i^\dagger c_i$ on spinless fermions/hard-core bosons). Define the Abelian unital $*$-subalgebra
$$\mathcal{C}_i := \{ A \in \mathcal{B}(\mathcal{H}_i) : [A, q_i] = 0 \} \subset \mathcal{B}(\mathcal{H}_i),$$
which consists precisely of all operators diagonal in the eigenbasis of $q_i$. For any finite subset $S \subset \Gamma$, define the **charge-diagonal subalgebra** $\mathcal{D}_S := \bigotimes_{i \in S} \mathcal{C}_i \subset \mathcal{B}_S$ (with $\mathcal{D}_\emptyset := \mathbb{C} I$). For any nested pair of subsets $A \subset S \subset \Gamma$, define the **active-support subalgebra**
$$\mathcal{A}(A; S) := \mathcal{B}_A \otimes \mathcal{D}_{S \setminus A} \subset \mathcal{B}_S. \tag{2.1}$$
Thus an operator $O \in \mathcal{A}(A; S)$ acts trivially outside $S$, acts within the Abelian charge-diagonal algebra $\mathcal{C}_i$ on every *passive* site $i \in S \setminus A$, and may act arbitrarily on its *active* support $A$. In particular, $\mathcal{A}(\emptyset; S) = \mathcal{D}_S$ consists exclusively of mutually commuting charge-diagonal interactions.

### 2.2 Charge-Forcing Mechanisms (Classes I, II, and III)

We now prove that multiple independent extensive conservation laws algebraically force a large fraction of $k$-local interactions into $\mathcal{D}_X = \mathcal{A}(\emptyset; X)$.

> **Lemma 1 (Algebraic Charge-Forcing Lemma).**
> 1. **Class I ($M$-Sublattice $U(1)^M$ Conservation).** Let $\Gamma = \bigsqcup_{a=1}^M \Gamma_a$ be a partition into $M \ge 2$ sublattices, and define $M$ independent extensive commuting charges
>    $$Q_a := \sum_{i \in \Gamma_a} q_i \qquad (a = 1, \dots, M).$$
>    Call $X \subset \Gamma$ a *rainbow* subset if $|X \cap \Gamma_a| \le 1$ for every $a = 1, \dots, M$. If $h_X \in \mathcal{B}_X$ satisfies $[h_X, Q_a] = 0$ for all $a = 1, \dots, M$ and $X$ is rainbow, then $h_X \in \mathcal{D}_X = \mathcal{A}(\emptyset; X)$. In particular, for $k = 2$, **every** inter-sublattice two-body interaction $h_{\{i,j\}}$ ($i \in \Gamma_a$, $j \in \Gamma_b$, $a \ne b$) is forced into $\mathcal{D}_{\{i,j\}}$.
> 2. **Class II ($M$-Multipole Conservation in 1D).** Let $\Gamma = \{1, 2, \dots, N\} \subset \mathbb{Z}$, and define $M \ge 2$ independent extensive commuting multipole charges
>    $$Q_r := \sum_{x=1}^N x^r q_x \qquad (r = 0, 1, \dots, M-1).$$
>    If $h_X \in \mathcal{B}_X$ satisfies $[h_X, Q_r] = 0$ for all $r = 0, 1, \dots, M-1$ and $|X| \le M$, then $h_X \in \mathcal{D}_X = \mathcal{A}(\emptyset; X)$. In particular, **every** interaction $h_X$ of spatial diameter $\mathrm{diam}(X) := \max(X) - \min(X) \le M - 1$ satisfies $|X| \le \mathrm{diam}(X) + 1 \le M$ and is forced into $\mathcal{D}_X$.

*Remark (Global-to-termwise conservation at zero norm cost).* Whenever a $k$-local Hamiltonian $H(t) = \sum_{|X| \le k} h_X(t)$ satisfies the **global** conservation law $[H(t), Q_a] = 0$ for all $a$ (Class I) or $[H(t), Q_r] = 0$ for all $r$ (Class II), each $Q_\alpha = \sum_i c_{\alpha, i} q_i$ is a sum of strictly on-site Hermitian operators, so the unitary group $U(\mathbf{s}) := \exp\!\big(i \sum_\alpha s_\alpha Q_\alpha\big) = \bigotimes_{i \in \Gamma} \exp\!\big(i (\sum_\alpha s_\alpha c_{\alpha, i}) q_i\big)$ factorizes as an **on-site product unitary**. Consequently, the ergodic symmetry projection on the finite-dimensional algebra $\mathcal{B}(\mathcal{H})$,
$$\mathcal{P}_{\mathrm{sym}}(O) := \lim_{L \to \infty} \frac{1}{(2L)^M} \int_{[-L, L]^M} U(\mathbf{s})\, O\, U(\mathbf{s})^\dagger\, d^M\mathbf{s},$$
maps every local algebra $\mathcal{B}_X$ into itself, is an operator-norm contraction ($\|\mathcal{P}_{\mathrm{sym}}(h_X(t))\| \le \|h_X(t)\|$), and satisfies $H(t) = \mathcal{P}_{\mathrm{sym}}(H(t)) = \sum_{|X| \le k} \tilde{h}_X(t)$ where every term $\tilde{h}_X(t) := \mathcal{P}_{\mathrm{sym}}(h_X(t)) \in \mathcal{B}_X$ individually commutes with every charge $Q_\alpha$ without increasing the local norm $\Lambda$ (or any termwise envelope bound). Without loss of generality, Lemma 1 therefore applies termwise directly from the global conservation hypothesis.

*Proof.* Let $\{|\boldsymbol{\alpha}\rangle = \bigotimes_{i \in X} |\alpha_i\rangle\}$ be the orthonormal product eigenbasis of $\{q_i\}_{i \in X}$ on $\mathcal{H}_X$, with eigenvalues $q_i |\alpha_i\rangle = \lambda_i(\alpha_i) |\alpha_i\rangle$.

*(1) Class I.* Let $X$ be rainbow and fix any $i \in X$. Let $a(i) \in \{1, \dots, M\}$ be the unique sublattice containing $i$. Because $|X \cap \Gamma_{a(i)}| = 1$, every site $j \in \Gamma_{a(i)} \setminus \{i\}$ lies outside $X$, so $[h_X, q_j] = 0$. Therefore
$$0 = [h_X, Q_{a(i)}] = [h_X, q_i] \qquad \forall i \in X.$$
Taking matrix elements gives $0 = \langle \boldsymbol{\alpha} | [h_X, q_i] | \boldsymbol{\beta} \rangle = \big(\lambda_i(\beta_i) - \lambda_i(\alpha_i)\big) \langle \boldsymbol{\alpha} | h_X | \boldsymbol{\beta} \rangle$. By non-degeneracy of $q_i$, $\lambda_i(\beta_i) \ne \lambda_i(\alpha_i)$ whenever $\beta_i \ne \alpha_i$, forcing $\langle \boldsymbol{\alpha} | h_X | \boldsymbol{\beta} \rangle = 0$ unless $\alpha_i = \beta_i$ for all $i \in X$. Thus $h_X$ is diagonal in $\{|\boldsymbol{\alpha}\rangle\}$, i.e., $h_X \in \mathcal{D}_X$.

*(2) Class II.* Let $X = \{x_1, \dots, x_m\} \subset \{1, \dots, N\}$ with $m = |X| \le M$ distinct integers. Because $[h_X, q_y] = 0$ for all $y \notin X$,
$$0 = \langle \boldsymbol{\alpha} | [h_X, Q_r] | \boldsymbol{\beta} \rangle = \left(\sum_{j=1}^m x_j^r \, \Delta_j\right) \langle \boldsymbol{\alpha} | h_X | \boldsymbol{\beta} \rangle \qquad (r = 0, 1, \dots, M-1),$$
where $\Delta_j := \lambda_{x_j}(\beta_{x_j}) - \lambda_{x_j}(\alpha_{x_j})$. The top $m \times m$ block of the $M \times m$ Vandermonde matrix $(x_j^r)_{0 \le r \le M-1,\, 1 \le j \le m}$ has determinant $\prod_{1 \le a < b \le m}(x_b - x_a) \ne 0$, so the linear system $\sum_{j=1}^m x_j^r \Delta_j = 0$ ($0 \le r \le m-1$) implies $\Delta_j = 0$ for all $j = 1, \dots, m$. By non-degeneracy of each $q_{x_j}$, this forces $\boldsymbol{\alpha} = \boldsymbol{\beta}$ whenever $\langle \boldsymbol{\alpha} | h_X | \boldsymbol{\beta} \rangle \ne 0$. Hence $h_X \in \mathcal{D}_X$. $\square$

### 2.3 Unified Charge-Constrained Decomposition and Explicit $\epsilon(M)$ Bounds

Motivated by Lemma 1, we define the **Active-Support Charge-Constrained Class** $\mathcal{C}(\Gamma, k, \Lambda, \epsilon)$ (for $\epsilon \in (0, 1]$) as the set of $T$-periodic $k$-local Hamiltonians $H(t) = \sum_{|X|\le k} h_X(t)$ of local norm $\Lambda$ admitting a decomposition into disjoint (or additive) $k$-local Hermitian potentials
$$H(t) = D(t) + K(t), \qquad D(t) = \sum_{|Y| \le k} d_Y(t), \qquad K(t) = \sum_{|X| \le k} k_X(t), \tag{2.2}$$
satisfying:
- **(H1) Charge-diagonal forcing:** $d_Y(t) \in \mathcal{D}_Y = \mathcal{A}(\emptyset; Y)$ for all $Y$ and $t \in [0, T]$ (in particular $[d_Y(t), d_{Y'}(t')] = 0$ for all $Y, Y', t, t'$);
- **(H2) Norm budget:**
  $$\Lambda_D := \sup_{t \in [0, T]} \max_{i \in \Gamma} \sum_{Y \ni i} \|d_Y(t)\| \le \Lambda, \qquad \Lambda_K := \sup_{t \in [0, T]} \max_{i \in \Gamma} \sum_{X \ni i} \|k_X(t)\| \le \epsilon \Lambda. \tag{2.3}$$

By Lemma 1, conservation of $Q_1, \dots, Q_M$ automatically places a Hamiltonian in $\mathcal{C}(\Gamma, k, \Lambda, \epsilon)$ with explicit $\epsilon = \epsilon(M)$:

- **Class I-unif (Uniform $M$-sublattice $k=2$ couplings):** On a lattice where each site $i \in \Gamma_a$ has equal-norm couplings $J$ to $\Delta_{\mathrm{intra}}$ neighbors in $\Gamma_a$ and $\Delta_{\mathrm{inter}}$ neighbors in $\Gamma \setminus \Gamma_a$ (e.g., $M$ coupled 1D chains of length $L$, $N = ML$, with $\Delta_{\mathrm{intra}} = 2$, $\Delta_{\mathrm{inter}} = M - 1$; or a 1D ring with range-$M$ uniform couplings, $\Delta_{\mathrm{intra}} = 2$, $\Delta_{\mathrm{inter}} = 2(M-1)$), every inter-sublattice bond is forced into $D(t)$ by Lemma 1(1), giving
  $$\epsilon(M) = \frac{\Delta_{\mathrm{intra}}}{\Delta_{\mathrm{intra}} + \Delta_{\mathrm{inter}}} = \frac{1}{M} \quad (\text{range-}M \text{ ring}) \qquad \text{or} \qquad \frac{2}{M+1} \quad (M\text{-chain ladder}). \tag{2.4}$$
- **Class I-pow (Power-law $k=2$ envelope on 1D chain):** With periodic sublattices $\Gamma_a = \{i : i \equiv a \pmod M\}$ and pair-norm envelope $\sup_t \|h_{\{i,j\}}(t)\| \le \frac{\Lambda}{2\zeta(\alpha)} |i-j|^{-\alpha}$ ($\alpha > 1$, automatically ensuring local norm $\le \Lambda$ uniformly in $N$ and $M$, saturated at bulk sites as $N \to \infty$), only distances $|i-j| \in M\mathbb{Z}_{>0}$ can be non-diagonal, giving unconditionally for every finite $N$:
  $$\epsilon(M) \le \frac{2}{2\zeta(\alpha)} \sum_{m=1}^\infty (m M)^{-\alpha} = M^{-\alpha}. \tag{2.5}$$
- **Class I-exp (Exponentially decaying $k=2$ envelope on 1D chain):** With $\Gamma_a = \{i : i \equiv a \pmod M\}$ and pair-norm envelope $\sup_t \|h_{\{i,j\}}(t)\| \le \frac{\Lambda(1 - e^{-\mu})}{2 e^{-\mu}} e^{-\mu |i-j|}$ ($\mu > 0$, automatically ensuring local norm $\le \Lambda$ uniformly in $N$ and $M$, saturated at bulk sites as $N \to \infty$), only distances $|i-j| \in M\mathbb{Z}_{>0}$ can be non-diagonal, giving unconditionally for every finite $N$:
  $$\epsilon(M) \le \frac{1 - e^{-\mu}}{e^{-\mu}} \sum_{m=1}^\infty e^{-\mu m M} = \frac{e^{-\mu(M-1)}(1 - e^{-\mu})}{1 - e^{-\mu M}} \le e^{-\mu(M-1)}. \tag{2.6}$$
- **Class II-exp ($M$-multipole conservation with exponential diameter envelope):** Let $H(t)$ on $\Gamma = \{1, \dots, N\}$ have locality $k \ge M + 1$ (so non-trivial off-diagonal multipole-conserving interactions exist) and conserve $Q_0, \dots, Q_{M-1}$, with interaction norms bounded by an exponential diameter envelope $\sum_{X \ni i,\, \mathrm{diam}(X) = r} \|h_X(t)\| \le \Lambda (1 - e^{-\mu}) e^{-\mu(r-1)}$ for $r \ge 1$. By Lemma 1(2), every term with $r = \mathrm{diam}(X) \le M - 1$ lies in $D(t)$, yielding
  $$\epsilon(M) \le \sum_{r = M}^\infty (1 - e^{-\mu}) e^{-\mu(r-1)} = e^{-\mu(M-1)}. \tag{2.7}$$
- **Class III (Quasi-conserved charges):** Let $H(t) = H_{\mathrm{sym}}(t) + W(t)$, where $H_{\mathrm{sym}}(t) \in \mathcal{C}(\Gamma, k, \Lambda_{\mathrm{sym}}, \epsilon_{\mathrm{sym}})$ obeys the conservation laws of Class I or II and $W(t)$ is an arbitrary $k$-local periodic symmetry-breaking perturbation with local norm $\Lambda_W \le \eta \Lambda$ ($\Lambda_{\mathrm{sym}} + \Lambda_W \le \Lambda$). Placing $W(t)$ into $K(t)$ immediately gives $H(t) \in \mathcal{C}(\Gamma, k, \Lambda, \epsilon)$ with $\epsilon = \epsilon_{\mathrm{sym}} + \eta$, while each charge $Q_a$ is quasi-conserved with drift rate $\frac{1}{N}\|[H(t), Q_a]\| \le 2 k \eta \Lambda \max_i \|q_i\|$.

---

## 3. Two-Parameter Active-Support Potential Algebra

An **active-support potential** is a collection $Z = \{Z_{A, S}(t)\}_{A \subset S \subset \Gamma,\, S \ne \emptyset}$ of measurable $T$-periodic operators on non-empty supports $S \ne \emptyset$ (dropping any scalar constant $c(t) I$, which commutes with all operators and produces zero energy drift) with $Z_{A, S}(t) \in \mathcal{A}(A; S)$, representing $Z(t) = \sum_{A \subset S,\, S \ne \emptyset} Z_{A, S}(t)$. For decay parameters $\kappa \ge 0$ and $\mu \ge 0$, define the **two-parameter active-support norm**
$$\|Z\|_{\kappa, \mu} := \max_{i \in \Gamma} \sum_{\substack{A \subset S \subset \Gamma \\ i \in S}} e^{\kappa |S| + \mu |A|} \sup_{t \in [0, T]} \|Z_{A, S}(t)\|. \tag{3.1}$$
Immediately, $\|Z\|_{\kappa', \mu'} \le \|Z\|_{\kappa, \mu}$ whenever $0 \le \kappa' \le \kappa$ and $0 \le \mu' \le \mu$, and the global operator norm is bounded uniformly in $N$ by
$$\sup_{t \in [0, T]} \|Z(t)\| \le \sum_{A \subset S} \sup_t \|Z_{A, S}(t)\| \le \sum_{i \in \Gamma} \sum_{\substack{A \subset S \\ i \in S}} \sup_t \|Z_{A, S}(t)\| \le N \|Z\|_{0, 0}. \tag{3.2}$$
Note also the crucial asymmetry on the initial potentials $D(t)$ and $K(t)$ of (2.2)–(2.3): because every term $d_Y(t)$ of $D(t)$ has **empty active support** ($A = \emptyset$, $|A| = 0$),
$$\|D\|_{\kappa, \mu} = \|D\|_{\kappa, 0} \le e^{\kappa k} \Lambda_D \quad \forall \mu \ge 0, \qquad \|K\|_{\kappa, \mu} \le e^{(\kappa + \mu) k} \Lambda_K. \tag{3.3}$$

> **Lemma 2 (Active-Support Commutator Algebra).** Let $Z_1 \in \mathcal{A}(A_1; S_1)$ and $Z_2 \in \mathcal{A}(A_2; S_2)$. Then:
> 1. $[Z_1, Z_2] = 0$ whenever $(S_1 \cap A_2) \cup (A_1 \cap S_2) = \emptyset$;
> 2. $[Z_1, Z_2] \in \mathcal{A}(A_1 \cup A_2;\, S_1 \cup S_2)$.

*Proof.* (1) Fix any site $i \in \Gamma$. If $i \notin S_1 \cap S_2$, at least one of $Z_1, Z_2$ acts as $I_i$ on site $i$. If $i \in S_1 \cap S_2$, then $(S_1 \cap A_2) \cup (A_1 \cap S_2) = \emptyset$ implies $i \notin A_1$ and $i \notin A_2$, so both $Z_1$ and $Z_2$ act within the Abelian subalgebra $\mathcal{C}_i$ on site $i$. Writing $Z_1, Z_2$ as finite sums of pure tensors respecting $\mathcal{A}(A_1; S_1)$ and $\mathcal{A}(A_2; S_2)$, every pair of tensor factors commutes on every site $i \in \Gamma$, hence $[Z_1, Z_2] = 0$.

(2) Both $Z_1 Z_2$ and $Z_2 Z_1$ act as $I$ outside $S_1 \cup S_2$. For any site $i \in (S_1 \cup S_2) \setminus (A_1 \cup A_2)$, we have $i \notin A_1$ and $i \notin A_2$, so both $Z_1$ and $Z_2$ act inside the unital algebra $\mathcal{C}_i$ (noting $I_i \in \mathcal{C}_i$). Since $\mathcal{C}_i$ is closed under multiplication and linear combinations, $[Z_1, Z_2]$ acts inside $\mathcal{C}_i$ on every $i \in (S_1 \cup S_2) \setminus (A_1 \cup A_2)$, i.e., $[Z_1, Z_2] \in \mathcal{A}(A_1 \cup A_2;\, S_1 \cup S_2)$. $\square$

Accordingly, for two potentials $Z = \{Z_{A_1, S_1}\}$ and $W = \{W_{A_2, S_2}\}$, we define the commutator potential $[Z, W]$ by
$$([Z, W])_{A, S} := \sum_{\substack{A_1 \subset S_1,\; A_2 \subset S_2 \\ S_1 \cup S_2 = S,\; A_1 \cup A_2 = A \\ (S_1 \cap A_2) \cup (A_1 \cap S_2) \ne \emptyset}} [Z_{A_1, S_1}, W_{A_2, S_2}] \in \mathcal{A}(A; S), \tag{3.4}$$
which defines $\mathrm{ad}_Z(W) := [Z, W]$ and inductively $\mathrm{ad}_Z^m(W)$ as potentials.

> **Lemma 3 (Two-Parameter Commutator Bounds).** Let $\kappa > \kappa' \ge 0$, $\mu > \mu' \ge 0$, and set $\delta\kappa := \kappa - \kappa' > 0$, $\delta\mu := \mu - \mu' > 0$.
> 1. **General pair:** For any two potentials $Z, W$,
>    $$\|[Z, W]\|_{\kappa', \mu'} \le \frac{4}{e}\left(\frac{1}{\delta\kappa} + \frac{1}{\delta\mu}\right) \|Z\|_{\kappa, \mu} \, \|W\|_{\kappa, \mu}. \tag{3.5}$$
> 2. **Diagonal $k$-local pair:** If $D$ is a strictly $k$-local diagonal potential ($D_{A_1, S_1} = 0$ unless $A_1 = \emptyset$ and $|S_1| \le k$), then for any potential $W$,
>    $$\|[D, W]\|_{\kappa', \mu'} \le 2\left(\frac{1}{e\,\delta\mu} + k\right) \|D\|_{\kappa', 0} \, \|W\|_{\kappa, \mu}. \tag{3.6}$$
> 3. **Iterated commutators ($m \ge 1$):** For any potentials $A, Z$ and strictly $k$-local diagonal $D$,
>    $$\frac{1}{m!}\|\mathrm{ad}_A^m(Z)\|_{\kappa', \mu'} \le \left[4\left(\frac{1}{\delta\kappa} + \frac{1}{\delta\mu}\right)\|A\|_{\kappa, \mu}\right]^m \|Z\|_{\kappa, \mu}, \tag{3.7}$$
>    $$\frac{1}{m!}\|\mathrm{ad}_A^m(D)\|_{\kappa', \mu'} \le 2\left(\frac{1}{\delta\mu} + e k\right)\|D\|_{\kappa, 0}\,\|A\|_{\kappa, \mu}\left[4\left(\frac{1}{\delta\kappa} + \frac{1}{\delta\mu}\right)\|A\|_{\kappa, \mu}\right]^{m-1}. \tag{3.8}$$

*Proof.* Using $\|[Z_{A_1, S_1}, W_{A_2, S_2}]\| \le 2 \|Z_{A_1, S_1}\|\|W_{A_2, S_2}\|$, $|S_1 \cup S_2| \le |S_1| + |S_2|$, and $|A_1 \cup A_2| \le |A_1| + |A_2|$, fix any $i \in \Gamma$:
$$\sum_{\substack{A \subset S \\ i \in S}} e^{\kappa' |S| + \mu' |A|} \sup_t \|([Z, W])_{A, S}(t)\| \le 2 \sum_{\substack{(A_1, S_1), (A_2, S_2) \\ i \in S_1 \cup S_2 \\ (S_1 \cap A_2) \cup (A_1 \cap S_2) \ne \emptyset}} e^{\kappa'|S_1| + \mu'|A_1|} e^{\kappa'|S_2| + \mu'|A_2|} \sup_t\|Z_{A_1, S_1}\| \sup_t\|W_{A_2, S_2}\|.$$
Cover the condition "$i \in S_1 \cup S_2$ and $(S_1 \cap A_2) \cup (A_1 \cap S_2) \ne \emptyset$" by four overlapping subcases:
- **Subcase 1 ($i \in S_1$ and $\exists j \in S_1 \cap A_2 \subset S_2$):** Summing first over $j \in S_1$ ($|S_1|$ choices) and then $(A_2, S_2)$ with $j \in S_2$ gives at most
  $$2 \left(\sum_{i \in S_1} |S_1| e^{\kappa'|S_1| + \mu'|A_1|} \sup_t\|Z_{A_1, S_1}\|\right) \|W\|_{\kappa', \mu'}.$$
- **Subcase 2 ($i \in S_1$ and $\exists j \in A_1 \cap S_2$):** Summing over $j \in A_1$ ($|A_1|$ choices) gives at most
  $$2 \left(\sum_{i \in S_1} |A_1| e^{\kappa'|S_1| + \mu'|A_1|} \sup_t\|Z_{A_1, S_1}\|\right) \|W\|_{\kappa', \mu'}.$$
- **Subcase 3 ($i \in S_2$ and $\exists j \in S_2 \cap A_1$):** By symmetry with Subcase 1, at most
  $$2 \|Z\|_{\kappa', \mu'} \left(\sum_{i \in S_2} |S_2| e^{\kappa'|S_2| + \mu'|A_2|} \sup_t\|W_{A_2, S_2}\|\right).$$
- **Subcase 4 ($i \in S_2$ and $\exists j \in A_2 \cap S_1$):** By symmetry with Subcase 2, at most
  $$2 \|Z\|_{\kappa', \mu'} \left(\sum_{i \in S_2} |A_2| e^{\kappa'|S_2| + \mu'|A_2|} \sup_t\|W_{A_2, S_2}\|\right).$$

Applying the elementary bound $x e^{-\delta x} \le (e\delta)^{-1}$ (for all $x \ge 0$, $\delta > 0$) to $|S_r| e^{-\delta\kappa |S_r|} \le (e\,\delta\kappa)^{-1}$ and $|A_r| e^{-\delta\mu |A_r|} \le (e\,\delta\mu)^{-1}$, and summing all four subcases yields (3.5).

For (3.6), take $Z = D$ with $A_1 = \emptyset$ and $|S_1| \le k$. Then Subcases 2 and 3 vanish identically (as $A_1 = \emptyset$), Subcase 1 uses $|S_1| \le k$ directly (giving $2 k \|D\|_{\kappa', 0} \|W\|_{\kappa', \mu'}$), and Subcase 4 uses $|A_2| e^{-\delta\mu |A_2|} \le (e\,\delta\mu)^{-1}$ (giving $\frac{2}{e\,\delta\mu}\|D\|_{\kappa', 0}\|W\|_{\kappa', \mu}$). Summing yields (3.6) with **no $1/\delta\kappa$ dependence**.

For (3.7)–(3.8), subdivide $[\kappa', \kappa]$ and $[\mu', \mu]$ into $m$ equal slices of widths $\delta\kappa / m$ and $\delta\mu / m$. Applying (3.5) $m$ times gives
$$\frac{1}{m!}\|\mathrm{ad}_A^m(Z)\|_{\kappa', \mu'} \le \frac{m^m}{m! e^m} \left[4\left(\frac{1}{\delta\kappa} + \frac{1}{\delta\mu}\right)\|A\|_{\kappa, \mu}\right]^m \|Z\|_{\kappa, \mu}.$$
Because $e^m = \sum_{r=0}^\infty \frac{m^r}{r!} > \frac{m^m}{m!}$ for every integer $m \ge 1$, we have $\frac{m^m}{m! e^m} < 1$, proving (3.7). For (3.8), apply (3.6) on the first slice to $W_1 = [A, D] = -[D, A]$ (yielding factor $2(\frac{m}{e\,\delta\mu} + k)\|D\|_{\kappa, 0}\|A\|_{\kappa, \mu}$) and (3.5) on the remaining $m - 1$ slices:
$$\frac{1}{m!}\|\mathrm{ad}_A^m(D)\|_{\kappa', \mu'} \le \frac{m^m}{m! e^m} \cdot 2\left(\frac{1}{\delta\mu} + \frac{e k}{m}\right)\|D\|_{\kappa, 0}\|A\|_{\kappa, \mu}\left[4\left(\frac{1}{\delta\kappa} + \frac{1}{\delta\mu}\right)\|A\|_{\kappa, \mu}\right]^{m-1},$$
and $\frac{m^m}{m! e^m} < 1$, $\frac{ek}{m} \le ek$ yield (3.8). $\square$

Notice the key structural miracle of (3.6) and (3.8): commutators with the dominant diagonal part $D$ depend **only on $1/\delta\mu$**, never on $1/\delta\kappa$! Because $\|D\|_{\kappa, \mu} = \|D\|_{\kappa, 0}$ is completely independent of $\mu$, we are free to choose $\mu_0 \sim \frac{1}{k}\ln(1/\epsilon) \gg \kappa_0$, shrinking $1/\delta\mu$ by a factor of $\ln(1/\epsilon)$ while paying only an $e^{\mu_0 k}$ price on the small off-diagonal part $\|K\|_{\kappa_0, \mu_0} \le e^{\kappa_0 k} (e^{\mu_0 k} \epsilon) \Lambda$.

---

## 4. Main Theorem: Uniform-in-$N$ Strengthened Prethermalization Bound

For any $\epsilon \in (0, 1]$ and $C_0 \in [1, 2]$, define the two-variable optimization function
$$H(v, u;\, \epsilon, C_0) := e^v \left[\frac{1}{u} + 6 C_0 \left(\frac{1}{v} + \frac{1}{u}\right) e^u \epsilon\right] \qquad (v > 0,\; u > 0), \tag{4.1}$$
and its infimum
$$H_*(\epsilon, C_0) := \inf_{v > 0,\; u > 0} H(v, u;\, \epsilon, C_0). \tag{4.2}$$

> **Theorem 1 (Strengthened Floquet Prethermalization under Multiple Conservation Laws).**
> Let $H(t) = D(t) + K(t) \in \mathcal{C}(\Gamma, k, \Lambda, \epsilon)$ be a $T$-periodic $k$-local Hamiltonian ($T = 2\pi/\Omega$, $k \ge 2$) on a lattice of $N$ sites satisfying Hypotheses (H1)–(H2) (in particular, any Hamiltonian in Class I, II, or III). Set $C_0 := 1$ if $D(t)$ is time-independent and $C_0 := 2$ for general time-periodic $D(t)$.
>
> Fix any $v > 0$ and $u > 0$, and suppose the driving frequency $\Omega$ satisfies
> $$\Omega \ge 8\pi e^v k \Lambda \qquad \text{and} \qquad n_* := \left\lfloor \frac{7}{32\pi e \, H(v, u;\, \epsilon, C_0)} \cdot \frac{\Omega}{k\Lambda} - \frac{e^{1+v}}{2 H(v, u;\, \epsilon, C_0)} \right\rfloor \ge 1. \tag{4.3}$$
> Then there exist a $T$-periodic unitary frame transformation $W(t)$ with $W(mT) = I$ for all $m \in \mathbb{Z}$, a time-independent Hermitian effective Hamiltonian $H_{\mathrm{eff}}$, and a $T$-periodic remainder $V_{n_*}(t)$ such that the transformed evolution $\widetilde{U}(t) := W(t) U(t)$ is generated by $H_{n_*}(t) = H_{\mathrm{eff}} + V_{n_*}(t)$ and satisfies the following bounds **uniformly in the system size $N$**:
> 1. **Exponentially suppressed remainder potential:** With $\kappa_{n_*} := \frac{v}{2k}$ and $\mu_{n_*} := \frac{u}{2k}$,
>    $$\|V_{n_*}\|_{\kappa_{n_*}, \mu_{n_*}} \le 2 C_0 e^{v + u} \epsilon \Lambda \, e^{-n_*}. \tag{4.4}$$
> 2. **Closeness of $H_{\mathrm{eff}}$ to $H_0$:**
>    $$\frac{1}{N}\|H_{\mathrm{eff}} - H_0\| \le C_{\mathrm{close}}(v, u, \epsilon, C_0) \, \frac{2\pi k \Lambda^2}{\Omega}, \tag{4.5}$$
>    where $C_{\mathrm{close}} := 3(C_0 - 1) e^{2v+u}\epsilon + \frac{8}{7} C_0 e^{v+u}\epsilon\big(2 e^{1+v} + 4 H(v, u; \epsilon, C_0)\big)$.
> 3. **Strengthened stroboscopic effective-energy drift bound:** For all stroboscopic times $t = mT$ ($m \in \mathbb{N}$) and arbitrary initial states $|\psi(0)\rangle$,
>    $$\frac{1}{N}\left\| U^\dagger(mT) H_{\mathrm{eff}} U(mT) - H_{\mathrm{eff}} \right\| \le C_{\mathrm{drift}}(v, u, \epsilon, C_0) \, k \Lambda^2 (mT) \, e^{-n_*}, \tag{4.6}$$
>    where $C_{\mathrm{drift}} := 4 C_0 e^{v+u}\epsilon \left[1 + \frac{2}{eu} + \frac{8}{e} C_0 e^{v+u}\epsilon\left(\frac{1}{v} + \frac{1}{u}\right)\right]$. Consequently,
>    $$\frac{1}{N}\left|\langle \psi(mT) | H_0 | \psi(mT) \rangle - \langle \psi(0) | H_0 | \psi(0) \rangle\right| \le C_{\mathrm{drift}} k \Lambda^2 (mT) \, e^{-n_*} + 2 C_{\mathrm{close}} \frac{2\pi k \Lambda^2}{\Omega}. \tag{4.7}$$

### 4.1 Complete Self-Contained Proof of Theorem 1

Set $\kappa_0 := v/k$ and $\mu_0 := u/k$, so $e^{\kappa_0 k} = e^v$ and $e^{\mu_0 k} = e^u$.

#### Elementary Zero-Mean Integral Bound
For any measurable $T$-periodic operator-valued function $f(t)$ with time average $\bar{f} := \frac{1}{T}\int_0^T f(s)\,ds$, define $\tilde{f}(t) := f(t) - \bar{f}$. For every $t \in [0, T]$,
$$\int_0^t \tilde{f}(s)\,ds = \frac{T - t}{T}\int_0^t f(s)\,ds - \frac{t}{T}\int_t^T f(s)\,ds,$$
and therefore
$$\sup_{t \in [0, T]} \left\| \int_0^t \tilde{f}(s)\,ds \right\| \le \sup_{t \in [0, T]} \frac{2 t (T - t)}{T} \sup_{s \in [0, T]} \|f(s)\| = \frac{T}{2} \sup_{s \in [0, T]} \|f(s)\|. \tag{4.8}$$

#### Step 0: Exact Elimination of Time-Dependence in $D(t)$
Split $D(t) = D_{\mathrm{stat}} + D_{\mathrm{osc}}(t)$, where $D_{\mathrm{stat}} := \frac{1}{T}\int_0^T D(s)\,ds$ and $\int_0^T D_{\mathrm{osc}}(s)\,ds = 0$. Define the anti-Hermitian, $T$-periodic, purely charge-diagonal generator
$$A_0^{(D)}(t) := i \int_0^t D_{\mathrm{osc}}(s)\,ds \in \mathcal{D}, \qquad A_0^{(D)}(mT) = 0 \quad (m \in \mathbb{Z}).$$
If $D(t)$ is time-independent, $A_0^{(D)} \equiv 0$, $\widetilde{K}(t) = K(t)$, and $\|\widetilde{K}\|_{\kappa_0, \mu_0} \le e^{v+u}\epsilon\Lambda = C_0 e^{v+u}\epsilon\Lambda$ with $C_0 = 1$.

For general time-periodic $D(t)$, by (4.8) applied termwise to each $d_Y(t)$,
$$\|A_0^{(D)}\|_{\kappa_0, 0} \le \frac{T}{2} e^{\kappa_0 k} \Lambda_D = \frac{e^v T}{2} \Lambda_D.$$
Let $W_0(t) := e^{A_0^{(D)}(t)}$ ($W_0(mT) = I$). By Duhamel's formula, the unitary $U_0(t) := W_0(t) U(t)$ obeys $i \partial_t U_0(t) = \widetilde{H}(t) U_0(t)$ with
$$\widetilde{H}(t) = e^{\mathrm{ad}_{A_0^{(D)}(t)}} H(t) + i \frac{e^{\mathrm{ad}_{A_0^{(D)}(t)}} - 1}{\mathrm{ad}_{A_0^{(D)}(t)}} \big(\partial_t A_0^{(D)}(t)\big).$$
Since $A_0^{(D)}(t), D_{\mathrm{stat}}, D_{\mathrm{osc}}(t)$ all lie in the Abelian algebra $\mathcal{D}$, every commutator among them vanishes identically, while $i \partial_t A_0^{(D)}(t) = -D_{\mathrm{osc}}(t)$ cancels $D_{\mathrm{osc}}(t)$ exactly:
$$\widetilde{H}(t) = D_{\mathrm{stat}} + \widetilde{K}(t), \qquad \widetilde{K}(t) := e^{\mathrm{ad}_{A_0^{(D)}(t)}} K(t) = \sum_{m=0}^\infty \frac{1}{m!} \mathrm{ad}_{A_0^{(D)}(t)}^m K(t).$$
We bound $\|\frac{1}{m!}\mathrm{ad}_{A_0^{(D)}}^m K\|_{\kappa_0, \mu_0}$ directly without losing any decay rate! For a single term $k_X$ of $K(t)$ ($|X| \le k$, active support $A = X$) and $m$ terms $a_{Y_1}, \dots, a_{Y_m}$ of $A_0^{(D)}(t)$ (each having $A = \emptyset$ and $|Y_r| \le k$), Lemma 2 implies inductively that the active support remains **identically $X$** at every order $m$, so every $Y_r$ must satisfy $Y_r \cap X \ne \emptyset$ for the commutator to be nonzero, while the total support $S = X \cup Y_1 \cup \dots \cup Y_m$ satisfies $|S| \le |X| + \sum_{r=1}^m |Y_r|$. For any fixed site $i \in S$:
- If $i \in X$: for each $r = 1, \dots, m$, choose $j_r \in X$ ($\le k$ choices) and sum $Y_r \ni j_r$, yielding at most $\big(2 k \|A_0^{(D)}\|_{\kappa_0, 0}\big)^m \|K\|_{\kappa_0, \mu_0}$.
- If $i \in Y_p$ for some $p \in \{1, \dots, m\}$ ($m$ choices): sum $Y_p \ni i$, choose $j_p \in Y_p$ ($\le k$ choices), sum $X \ni j_p$, and for the remaining $m - 1$ indices $r \ne p$ choose $j_r \in X$ ($\le k$ choices) and sum $Y_r \ni j_r$, yielding at most $m \big(2 k \|A_0^{(D)}\|_{\kappa_0, 0}\big)^m \|K\|_{\kappa_0, \mu_0}$.

Setting $x_0 := 2 k \|A_0^{(D)}\|_{\kappa_0, 0} \le e^v k T \Lambda_D \le e^v k T \Lambda = \frac{2\pi e^v k \Lambda}{\Omega} \le \frac{1}{4}$ (by (4.3)), we obtain
$$\|\widetilde{K}\|_{\kappa_0, \mu_0} \le \sum_{m=0}^\infty \frac{m + 1}{m!} x_0^m \|K\|_{\kappa_0, \mu_0} = (1 + x_0) e^{x_0} \|K\|_{\kappa_0, \mu_0} \le 1.606 \|K\|_{\kappa_0, \mu_0} < 2 e^{v+u} \epsilon \Lambda, \tag{4.9}$$
and similarly, for the $m \ge 1$ terms (using $(1 + x)e^x - 1 \le 3x$ on $[0, 1/4]$, since $(1+x)e^x - 1$ is convex and attains $0.6051 < 0.75$ at $x = 1/4$),
$$\|\widetilde{K} - K\|_{\kappa_0, \mu_0} \le \big((1 + x_0) e^{x_0} - 1\big) \|K\|_{\kappa_0, \mu_0} \le 3 x_0 \|K\|_{\kappa_0, \mu_0} \le 3 e^{2v + u} \epsilon \, k T \Lambda^2. \tag{4.10}$$
Thus in both cases ($C_0 = 1$ or $2$), setting $d_0 := \|D_{\mathrm{stat}}\|_{\kappa_0, 0}$ and $K_0 := \|\widetilde{K}\|_{\kappa_0, \mu_0}$, we have
$$d_0 \le e^v \Lambda, \qquad K_0 \le C_0 e^{v + u} \epsilon \Lambda. \tag{4.11}$$

#### Steps $j = 0, 1, \dots, n_* - 1$: Uniform-Shrinking Active-Support ADHH Renormalization
Define uniform step sizes across the $n_*$ renormalization steps:
$$\delta\kappa := \frac{\kappa_0}{2 n_*} = \frac{v}{2 k n_*}, \qquad \delta\mu := \frac{\mu_0}{2 n_*} = \frac{u}{2 k n_*}, \qquad \kappa_j := \kappa_0 - j\,\delta\kappa, \qquad \mu_j := \mu_0 - j\,\delta\mu,$$
so $\kappa_{n_*} = \kappa_0 / 2 = v/(2k)$ and $\mu_{n_*} = \mu_0 / 2 = u/(2k)$. Define the step constants
$$\gamma := 2\left(\frac{1}{\delta\mu} + e k\right) = \frac{4 k n_*}{u} + 2 e k, \qquad \beta := 4\left(\frac{1}{\delta\kappa} + \frac{1}{\delta\mu}\right) = 8 k n_* \left(\frac{1}{v} + \frac{1}{u}\right). \tag{4.12}$$

Initialize at $j = 0$ with $H_0(t) := \widetilde{H}(t) = D_{\mathrm{stat}} + E_0 + V_0(t)$, where $E_0 := \frac{1}{T}\int_0^T \widetilde{K}(s)\,ds$, $V_0(t) := \widetilde{K}(t) - E_0$, and $\Delta_{-1}(t) := \widetilde{K}(t)$.
Recursively for $j = 0, 1, \dots, n_* - 1$, given $H_j(t) = D_{\mathrm{stat}} + E_j + V_j(t)$ with $V_j(t) = \Delta_{j-1}(t) - \overline{\Delta_{j-1}}$ (zero time-average), define the anti-Hermitian $T$-periodic generator
$$A_j(t) := i \int_0^t V_j(s)\,ds, \qquad A_j(mT) = 0 \quad (m \in \mathbb{Z}), \tag{4.13}$$
and apply the unitary frame transformation $W_{j+1}(t) := e^{A_j(t)}$ to obtain
$$H_{j+1}(t) = e^{\mathrm{ad}_{A_j(t)}} H_j(t) + i \frac{e^{\mathrm{ad}_{A_j(t)}} - 1}{\mathrm{ad}_{A_j(t)}} (\partial_t A_j(t)) = D_{\mathrm{stat}} + E_j + \Delta_j(t), \tag{4.14}$$
where $i \partial_t A_j(t) = -V_j(t)$ cancels the $m = 0$ term $V_j(t)$ identically, leaving
$$\Delta_j(t) := \sum_{m=1}^\infty \frac{1}{m!}\mathrm{ad}_{A_j(t)}^m(D_{\mathrm{stat}}) + \sum_{m=1}^\infty \frac{1}{m!}\mathrm{ad}_{A_j(t)}^m(E_j) + \sum_{m=1}^\infty \frac{m}{(m+1)!}\mathrm{ad}_{A_j(t)}^m(V_j(t)). \tag{4.15}$$
Set $E_{j+1} := E_j + \overline{\Delta_j}$ and $V_{j+1}(t) := \Delta_j(t) - \overline{\Delta_j}$.

Define $\delta_j := \|\Delta_{j-1}\|_{\kappa_j, \mu_j}$ (so $\delta_0 = K_0$), $e_j := \|E_j\|_{\kappa_j, \mu_j}$, $v_j := \|V_j\|_{\kappa_j, \mu_j}$, and $a_j := \|A_j\|_{\kappa_j, \mu_j}$. By (4.8), $a_j \le \frac{T}{2} \delta_j$ and $v_j \le 2 \delta_j$ for all $j \ge 0$.

**Inductive Claim:** For every $j = 0, 1, \dots, n_*$,
$$\delta_j \le e^{-j} K_0. \tag{4.16}$$

*Proof of Inductive Claim.* The base case $j = 0$ holds with equality ($\delta_0 = K_0$). Assume $\delta_r \le e^{-r} K_0$ holds for all $0 \le r \le j$ ($j \le n_* - 1$). First check $e_j + v_j$:
- If $j = 0$: $e_0 \le K_0$ and $v_0 \le 2 K_0$, so $e_0 + v_0 \le 3 K_0$.
- If $j \ge 1$: $e_j \le K_0 + \sum_{r=1}^j \delta_r \le K_0 \sum_{r=0}^\infty e^{-r} = \frac{e}{e-1} K_0$ and $v_j \le 2 \delta_j \le 2 e^{-1} K_0$, so
  $$e_j + v_j \le \left(\frac{e}{e - 1} + \frac{2}{e}\right) K_0 < 2.318 K_0 < 3 K_0.$$
Next verify $\beta a_j < \frac{1}{8}$. By (4.3), $n_*$ satisfies
$$\frac{16}{7} k T \Lambda \, H(v, u; \epsilon, C_0) \, n_* + \frac{8}{7} e^{1+v} k T \Lambda \le \frac{1}{e}. \tag{4.17}$$
Expanding (4.11)–(4.12) directly gives
$$\gamma d_0 + 3 \beta K_0 \le \left(\frac{4 k n_*}{u} + 2 e k\right) e^v \Lambda + 24 k n_* \left(\frac{1}{v} + \frac{1}{u}\right) C_0 e^{v+u}\epsilon\Lambda = 2 e^{1+v} k \Lambda + 4 k \Lambda \, H(v, u; \epsilon, C_0) \, n_*, \tag{4.18}$$
so (4.17) implies
$$\frac{4}{7} T \big(\gamma d_0 + 3 \beta K_0\big) \le \frac{1}{e}. \tag{4.19}$$
In particular, $3 T \beta K_0 \le \frac{7}{4 e}$, and since $a_j \le \frac{T}{2} \delta_j \le \frac{T}{2} K_0$,
$$\beta a_j \le \frac{1}{6}(3 T \beta K_0) \le \frac{7}{24 e} < 0.1073 < \frac{1}{8}, \qquad \sum_{m=1}^\infty (\beta a_j)^{m-1} = \frac{1}{1 - \beta a_j} < \frac{8}{7}. \tag{4.20}$$
Now apply Lemma 3 (3.7)–(3.8) to each of the three series in (4.15) (noting $\frac{m}{m+1} < 1$ in the third series):
$$\delta_{j+1} = \|\Delta_j\|_{\kappa_{j+1}, \mu_{j+1}} \le \frac{a_j}{1 - \beta a_j} \big(\gamma d_0 + \beta (e_j + v_j)\big) \le \frac{8}{7} \cdot \frac{T}{2}\delta_j \big(\gamma d_0 + 3 \beta K_0\big) = \frac{4}{7} T \big(\gamma d_0 + 3 \beta K_0\big) \delta_j \le e^{-1} \delta_j \le e^{-(j+1)} K_0.$$
This closes the induction for all $j = 0, \dots, n_*$.

#### Completion of Parts (1), (2), and (3)
Let $W(t) := e^{A_{n_*-1}(t)} \cdots e^{A_0(t)} e^{A_0^{(D)}(t)}$ and $H_{\mathrm{eff}} := D_{\mathrm{stat}} + E_{n_*}$. Because every generator vanishes at $t \in T \mathbb{Z}$, $W(mT) = I$ for all $m \in \mathbb{Z}$, and $\widetilde{U}(t) = W(t) U(t)$ solves $i \partial_t \widetilde{U}(t) = (H_{\mathrm{eff}} + V_{n_*}(t)) \widetilde{U}(t)$.

- **Part (1):** By (4.16), $\|V_{n_*}\|_{\kappa_{n_*}, \mu_{n_*}} = v_{n_*} \le 2 \delta_{n_*} \le 2 e^{-n_*} K_0 \le 2 C_0 e^{v+u}\epsilon\Lambda \, e^{-n_*}$, proving (4.4).
- **Part (2):** Write $H_{\mathrm{eff}} - H_0 = (E_0 - K_{\mathrm{stat}}) + \sum_{j=0}^{n_*-1} \overline{\Delta_j}$. First, by (4.10), $\|E_0 - K_{\mathrm{stat}}\|_{0, 0} \le \|\widetilde{K} - K\|_{\kappa_0, \mu_0} \le 3 (C_0 - 1) e^{2v+u} \epsilon \, k T \Lambda^2$ (which is $0$ when $C_0 = 1$). Second, for each $j \in \{0, \dots, n_* - 1\}$, we bound $\|\Delta_j\|_{0, 0}$ by applying Lemma 3 (3.7)–(3.8) from $(\kappa_j, \mu_j)$ directly to $(0, 0)$ in one step (since $\kappa_j \ge \frac{v}{2k}$ and $\mu_j \ge \frac{u}{2k}$, the one-shot constants $\gamma_c := \frac{4k}{u} + 2ek$ and $\beta_c := 8k(\frac{1}{v} + \frac{1}{u}) = \beta / n_* \le \beta$ are independent of $n_*$!). Thus $\beta_c a_j \le \beta a_j < 1/8$, and
  $$\|\Delta_j\|_{0, 0} \le \frac{4}{7} T \big(\gamma_c d_0 + 3 \beta_c K_0\big) \delta_j \le \frac{4}{7} k T \Lambda \big(2 e^{1+v} + 4 H(v, u; \epsilon, C_0)\big) e^{-j} K_0.$$
  Summing over $j = 0, \dots, n_* - 1$ using $\sum_{j=0}^{n_*-1} e^{-j} < \frac{e}{e-1} < 2$ and applying (3.2) proves (4.5).
- **Part (3):** Since $\widetilde{U}(mT) = W(mT) U(mT) = U(mT)$ and $\frac{d}{dt}\big(\widetilde{U}^\dagger(t) H_{\mathrm{eff}} \widetilde{U}(t)\big) = i \widetilde{U}^\dagger(t)[V_{n_*}(t), H_{\mathrm{eff}}]\widetilde{U}(t)$, integrating over $[0, mT]$ gives
  $$\left\| U^\dagger(mT) H_{\mathrm{eff}} U(mT) - H_{\mathrm{eff}} \right\| \le \int_0^{mT} \|[V_{n_*}(s), H_{\mathrm{eff}}]\| \, ds \le N (mT) \, \|[V_{n_*}, H_{\mathrm{eff}}]\|_{0, 0}.$$
  Split $H_{\mathrm{eff}} = D_{\mathrm{stat}} + E_{n_*}$ and apply Lemma 3 (3.5)–(3.6) from $(\kappa_{n_*}, \mu_{n_*}) = (\frac{v}{2k}, \frac{u}{2k})$ to $(0, 0)$ (so $\delta\kappa = \frac{v}{2k}$, $\delta\mu = \frac{u}{2k}$), using $\|D_{\mathrm{stat}}\|_{0, 0} \le \Lambda$, $\|E_{n_*}\|_{\kappa_{n_*}, \mu_{n_*}} < 2 K_0$, and $\|V_{n_*}\|_{\kappa_{n_*}, \mu_{n_*}} \le 2 e^{-n_*} K_0$:
  $$\|[D_{\mathrm{stat}}, V_{n_*}]\|_{0, 0} \le 2\left(\frac{2k}{eu} + k\right)\Lambda \cdot 2 e^{-n_*} K_0 = 4 k \Lambda K_0 \left(1 + \frac{2}{eu}\right) e^{-n_*},$$
  $$\|[E_{n_*}, V_{n_*}]\|_{0, 0} \le \frac{4}{e}\left(\frac{2k}{v} + \frac{2k}{u}\right) (2 K_0)(2 e^{-n_*} K_0) = \frac{32}{e} k K_0^2 \left(\frac{1}{v} + \frac{1}{u}\right) e^{-n_*}.$$
  Adding the two bounds and substituting $K_0 \le C_0 e^{v+u}\epsilon\Lambda$ yields (4.6). Finally, (4.7) follows immediately from (4.5)–(4.6) by the triangle inequality. $\square$

---

## 5. Asymptotic Exponent Enhancement, Corollaries, and Local Observables

> **Proposition 2 (Asymptotic Scaling of $H_*(\epsilon, C_0)$ and Parametric Exponent Enhancement).**
> Let $L := \ln(1/\epsilon)$. For every $\epsilon > 0$ such that $L > 3 \ln L + \ln(12 C_0)$ (e.g., all $\epsilon \le e^{-13}$ for $C_0 = 2$), choosing $v := 1/L$ and $u := L - 3 \ln L - \ln(12 C_0) > 0$ yields the explicit upper bound
> $$H_*(\epsilon, C_0) \le e^{1/L} \left[\frac{1}{L - 3\ln L - \ln(12 C_0)} + \frac{1}{2 L^2}\left(1 + \frac{1}{L u}\right)\right] = \frac{1}{L} + \mathcal{O}\!\left(\frac{\ln L}{L^2}\right). \tag{5.1}$$
> Consequently, optimizing $(v, u)$ in Theorem 1 yields an effective drift-rate exponent
> $$c(\epsilon) := \frac{7}{32\pi e \, k \, H_*(\epsilon, C_0)} = \frac{7}{32\pi e \, k} \ln\!\left(\frac{1}{\epsilon}\right)\big(1 - o(1)\big) \qquad (\epsilon \to 0^+), \tag{5.2}$$
> whose ratio to the charge-agnostic Mori–Kuwahara–Saito exponent $c_{\mathrm{MKS}} = \frac{\ln 2}{16\pi k}$ diverges as
> $$\frac{c(\epsilon)}{c_{\mathrm{MKS}}} = \frac{7}{2 e \ln 2 \, H_*(\epsilon, C_0)} = \frac{7}{2 e \ln 2} \ln\!\left(\frac{1}{\epsilon}\right)\big(1 - o(1)\big) \approx 1.8576 \ln\!\left(\frac{1}{\epsilon}\right)\big(1 - o(1)\big). \tag{5.3}$$
> Moreover, at the optimal $(v_*, u_*)$, both $C_{\mathrm{drift}} = \mathcal{O}(L^{-2})$ and $C_{\mathrm{close}} = \mathcal{O}(L^{-1})$ vanish as $\epsilon \to 0^+$. *Explicit crossover threshold vs. $c_{\mathrm{MKS}}$:* solving $H_*(\epsilon, C_0) = \frac{7}{2 e \ln 2} \approx 1.85758$ gives $c(\epsilon) > c_{\mathrm{MKS}}$ precisely for $\epsilon < \epsilon_{\mathrm{crit}} \approx 3.4236 \times 10^{-3}$ (general time-dependent $D(t)$, $C_0 = 2$) and $\epsilon < 6.8472 \times 10^{-3}$ (static $D$, $C_0 = 1$); above this threshold (e.g., $\epsilon = 0.1$ or $0.01$, where $c(\epsilon)/c_{\mathrm{MKS}} = 0.1166$ and $0.5830$ for $C_0 = 2$), the charge-agnostic MKS constant remains sharper than the general active-support bound.

*Proof.* Direct substitution of $v = 1/L$ and $u = L - 3\ln L - \ln(12 C_0)$ gives $e^u \epsilon = (12 C_0 L^3)^{-1}$, so $6 C_0 (v^{-1} + u^{-1}) e^u \epsilon = \frac{1}{2 L^2}(1 + (L u)^{-1})$, establishing (5.1)–(5.3). $\square$

### Corollary 3 (Explicit Multi-Charge Scaling Laws at Fixed $\Omega$, $\Lambda$, $k$, Uniform in $N$)
Combining Lemma 1, Eqs. (2.4)–(2.7), Theorem 1, and Proposition 2 yields the following rigorous scaling of the guaranteed prethermalization time $\tau_*^{(M)} := (C_{\mathrm{drift}} k \Lambda)^{-1} e^{n_*(\epsilon(M))}$ uniformly in $N \to \infty$ at the exact same $\Omega$ and $\Lambda$:

| Multi-charge class | Locality $k$ | Forced $\epsilon(M)$ | Asymptotic exponent $c(M)$ | Enhancement vs $c_{\mathrm{MKS}}$ |
| :--- | :---: | :---: | :---: | :---: |
| **Class I-unif** ($M$ sublattices, uniform range-$M$ / ladder) | $k = 2$ | $\Theta(1/M)$ | $\frac{7}{64\pi e} \ln M$ | $\approx 1.86 \ln M$ |
| **Class I-pow** ($M$ sublattices, power-law $r^{-\alpha}$, $\alpha > 1$) | $k = 2$ | $\le M^{-\alpha}$ | $\frac{7 \alpha}{64\pi e} \ln M$ | $\approx 1.86 \alpha \ln M$ |
| **Class I-exp** ($M$ sublattices, exponential $e^{-\mu r}$, fixed $\Lambda$) | $k = 2$ | $\le e^{-\mu(M-1)}$ | $\frac{7 \mu}{64\pi e}(M - 1)$ | $\approx 1.86 \mu (M - 1)$ |
| **Class II-exp** ($M$ multipoles $Q_0,\dots,Q_{M-1}$, exp. diam. env.) | $k \ge M+1$ | $\le e^{-\mu(M-1)}$ | $\frac{7 \mu}{32\pi e k}(M - 1)$ | $\approx 1.86 \mu (M - 1)$ |
| **Class III** (Quasi-conserved: Class I/II + symmetry breaking $\eta \Lambda$) | $k \ge 2$ | $\epsilon_{\mathrm{sym}}(M) + \eta$ | $\frac{7}{32\pi e k}\ln\frac{1}{\epsilon_{\mathrm{sym}} + \eta}$ | $\approx 1.86 \ln\frac{1}{\epsilon_{\mathrm{sym}} + \eta}$ |

**Remark on Local Observables (Extension of [1, Theorem 2] / [4, Theorem 2.3]).** When the underlying $k$-local interactions are additionally geometrically finite-range on a $d$-dimensional lattice (every initial term $h_X(t)$ has spatial diameter $\mathrm{diam}(X) \le R_0$), every commutator-generated term $(V_{n_*})_{A,S}$ has connected support with $\mathrm{diam}(S) \le R_0 |S|$, so our cardinality-decay bound (4.4) automatically implies exponential spatial localization at rate $\kappa_{n_*} / R_0 = v / (2 k R_0) > 0$ (uniform in $\Omega$ and $N$), and $H_{\mathrm{eff}}$ obeys a Lieb-Robinson bound with velocity $v_{\mathrm{LR}} = \mathcal{O}(\Lambda)$. Combining this with the Duhamel formula $\widetilde{U}^\dagger(t) O \widetilde{U}(t) - e^{i H_{\mathrm{eff}} t} O e^{-i H_{\mathrm{eff}} t} = i \int_0^t \widetilde{U}^\dagger(s)[V_{n_*}(s), e^{i H_{\mathrm{eff}} s} O e^{-i H_{\mathrm{eff}} s}]\widetilde{U}(s)\,ds$ yields, for every local observable $O$ and every stroboscopic time $t = mT$,
$$\left\| U^\dagger(mT) O U(mT) - e^{i H_{\mathrm{eff}} mT} O e^{-i H_{\mathrm{eff}} mT} \right\| \le C(O) (\Lambda mT + C'(O))^{d+1} \exp\!\left(-c(\epsilon)\frac{\Omega}{\Lambda}\right), \tag{5.4}$$
extending the local-observable approximation time window to the same parametrically enhanced timescale $\tau_*^{(M)} \sim \Lambda^{-1} \exp\big(\frac{c(M)}{d+1} \frac{\Omega}{\Lambda}\big)$.

**Physical Interpretation of the $\ln(1/\epsilon)$ Scaling.** The factor $\ln(1/\epsilon)$ is not a proof artifact—it captures the exact perturbative physics of energy absorption under charge-enforced diagonal dominance. To absorb one drive quantum $\Omega$ into the strongly interacting diagonal energy $D_{\mathrm{stat}}$ (whose local norm is $\approx \Lambda$), the system must apply at least $r_{\min} \sim \Omega / (2 k \Lambda)$ off-diagonal local moves from $K(t)$. Each move carries a matrix-element suppression $\Lambda_K / \Lambda_D \approx \epsilon$, yielding a resonant transition amplitude $\sim \epsilon^{\Omega / (2 k \Lambda)} = \exp\!\big(-\frac{\ln(1/\epsilon)}{2k}\frac{\Omega}{\Lambda}\big)$. Our two-parameter active-support proof elevates this physical scaling into a completely non-perturbative, operator-norm, uniform-in-$N$ theorem.

---

## 6. Genuine Interacting Energy Absorption and Exact Numerical Verification

### 6.1 Analytic Proof of Non-Triviality and Energy Absorption in Class I-exp

Consider the concrete 1D $k=2$ qubit model ($N = M L$ sites, one qubit per site, $M \ge 2$) in Class I-exp with periodic sublattices $\Gamma_a = \{i : i \equiv a \pmod M\}$ and strictly conserved charges $Q_a = \sum_{i \in \Gamma_a} \sigma_i^z$:
$$H^{(M)}(t) = \sum_{i < j,\, (i-j) \notin M\mathbb{Z}} J_{ij}(t) \sigma_i^z \sigma_j^z + \sum_{i < j,\, (i-j) \in M\mathbb{Z}} \Big[ J_{ij}^{\perp}(t)(\sigma_i^+ \sigma_j^- + \sigma_i^- \sigma_j^+) + J_{ij}^z(t) \sigma_i^z \sigma_j^z \Big] + \sum_{i=1}^N h_i \sigma_i^z, \tag{6.1}$$
with exponential bond envelope $\max_t \|h_{ij}(t)\| \le J_0 e^{-\mu |i-j|}$, zero-charge-projection longitudinal fields $\sum_{i \in \Gamma_a} h_i = 0$ (orthogonal to every $Q_a$, purely to lift accidental global spin-flip degeneracy), and exact total local norm $\Lambda = 1$.

1. **Single exponentially large connected sector (no fragmentation):** In the half-filling sector $(Q_1, \dots, Q_M) = (0, \dots, 0)$ (for even $L$), the Hilbert space dimension is $\binom{L}{L/2}^M = \Theta\!\big(2^N / N^{M/2}\big)$. Because nearest-neighbor intra-sublattice flip-flops $\sigma_i^+ \sigma_{i+M}^- + \text{h.c.}$ connect every spin configuration on $\Gamma_a$ to every other configuration with the same $Q_a$, the entire joint sector forms a **single connected Krylov subspace**.
2. **Extensive static energy bandwidth:** Comparing the alternating-domain configuration ($\sigma_i^z = (-1)^{\lfloor i/M \rfloor}$, where adjacent sites in the same block align) with the staggered Néel configuration ($\sigma_i^z = (-1)^i$) inside the half-filling sector shows that $E_{\max}(H_0) - E_{\min}(H_0) = \Theta(N \Lambda)$, providing a dense many-body continuum of final states at energy $E + \Omega$ for large $N$.
3. **Strong inter-sublattice entanglement and non-commuting drive:** The commutator between an intra-sublattice flip-flop $\sigma_i^+ \sigma_{i+M}^-$ ($i \in \Gamma_a$) and the dominant inter-sublattice Ising Hamiltonian $\sum_{l \notin \Gamma_a} J_{il} \sigma_i^z \sigma_l^z$ is $2 \sigma_i^+ \sigma_{i+M}^- \sum_{l \notin \Gamma_a} (J_{i+M, l} - J_{i, l}) \sigma_l^z \ne 0$, strongly entangling all $M$ sublattices and driving genuine non-integrable energy absorption.

### 6.2 Exact Verification Results (`verify_all.py`)

The standalone script `verify_all.py` executes five independent verification modules (full transcript in `verification_output.txt`; exit code `0`):

1. **Module 1 (Algebraic Lemmas):** Verifies Lemma 1(1) via exact SVD nullspace computation for qubits ($d=2$, $k=2,3$) and spin-1 ($d=3$, $k=2$) with max off-diagonal norm `0.00e+00`; verifies Lemma 1(2) via exact Vandermonde determinants and multipole eigenvalue separation for $M = 2, 3, 4$; verifies Lemma 2(1)–(2) on $N=6$ qubits to machine precision `0.00e+00`.
2. **Module 2 (Analytic Inequalities & Induction Closure):** Verifies $m^m/(m! e^m) < 1$ ($m = 1 \dots 500$), Step-0 bounds on $[0, 1/4]$, step-by-step closure of the ADHH induction (4.16)–(4.20) across a grid of $(C_0, k, \epsilon, \Omega/\Lambda)$, and exact optimized exponents:
   - $\epsilon = 10^{-3}$: $H_*(\epsilon, 2) = 1.12802$, $c(\epsilon)/c_{\mathrm{MKS}} = 1.6468$ (general $D(t)$) / $2.0876$ (static $D$);
   - $\epsilon = 10^{-6}$: $H_*(\epsilon, 2) = 0.23165$, $c(\epsilon)/c_{\mathrm{MKS}} = 8.0188$ (general) / $8.8472$ (static);
   - $\epsilon = 10^{-12}$: $H_*(\epsilon, 2) = 0.06739$, $c(\epsilon)/c_{\mathrm{MKS}} = 27.5644$ (general) / $28.6510$ (static), with $C_{\mathrm{drift}} = 1.45 \times 10^{-4}$.
3. **Module 3 (Exact Floquet ED of Class I-exp at Fixed $N=12$, $k=2$, $\Lambda = 1.000000$, $\mu = 1.0$):** Compares $M = 1$ (single global $U(1)$ charge baseline) against $M = 2, 3, 4$ conserved sublattice charges under a binary Floquet drive ($U(T) = e^{-i H_- T/2} e^{-i H_+ T/2}$), starting from a $\beta = 0.5$ thermal state of $H_0$:
   - Every $M = 1, 2, 3, 4$ exhibits non-integrable level repulsion ($\langle r \rangle = 0.5387, 0.4897, 0.4035, 0.4568$), extensive bandwidth ($\mathrm{BW} \in [2.98, 4.30]$), and genuine energy absorption at $\Omega = 1.5$ ($\mathrm{frac\_heat}(10^4) > 8.5 \times 10^{-3}$ and positive Fermi's golden rule weight).
   - At the **exact same** $N = 12$, $k = 2$, $\Lambda = 1.000000$, and $\Omega = 2.5$, heating after $10^4$ cycles drops monotonically by **$2182.4\times$** from $M = 1$ (`1.5855e-02`) to $M = 4$ (`7.2648e-06`), while the 2nd-order BCH effective-energy drift rate at $\Omega = 3.5$ drops by **$28.4\times$** from $M = 1$ (`6.9407e-06`) to $M = 4$ (`2.4421e-07`).
4. **Module 4 (Class II Dipole-Conserving ED & Class III Quasi-Conserved Stability):** Verifies an $N = 14$, $k = 4$, $M = 2$ dipole-conserving qubit chain (combining diameter-3 and diameter-4 $k=4$ dipole moves to avoid strong fragmentation [7]) at $\Lambda = 1.000000$ ($\mu = 0.8$, $\epsilon_{\mathrm{dip}} = 0.28695$), confirming exact conservation of $(Q_0, Q_1) = (7, 46)$, a large connected Krylov sector (`dim = 151/169`, $\mathrm{BW} = 1.589$), genuine heating at $\Omega = 0.8$ (`frac_heat(10^4) = 5.7947e-02`), and sharp suppression to `6.2681e-06` at $\Omega = 4.0$ ($9245\times$ reduction); also verifies smooth stability of the $M = 2$ effective-energy drift rate (`8.0720e-07` at $\eta = 0$ to `1.5548e-06` at $\eta = 0.30$) under weak charge-breaking inter-sublattice hopping at fixed $\Lambda \le 1$.
5. **Module 5 (Uniform-in-$N$ Rigorous Prethermal-Time Enhancement Summary):** Confirms linear-in-$M$ asymptotic exponent growth for Class I-exp ($\mu = 1.0$, $k = 2$, general time-dependent $D(t)$): $c(M)/c_{\mathrm{MKS}}$ rises from $1.9926$ at $M = 8$ to $5.4138$ at $M = 12$ and $10.0218$ at $M = 16$ (with $c(20)/c(10) = 4.366$), yielding a $10^{+13.51}\times$ longer guaranteed prethermalization time than the MKS baseline at $M = 16$ and $\Omega/\Lambda = 500$.

---

## 7. References

1. W. W. Ho, T. Mori, D. A. Abanin, and E. G. Dalla Torre, *Quantum and classical Floquet prethermalization*, Ann. Phys. **454**, 169297 (2023), `https://arxiv.org/abs/2212.00041`.
2. T. Mori, T. Kuwahara, and K. Saito, *Rigorous Bound on Energy Absorption and Generic Relaxation in Periodically Driven Quantum Systems*, Phys. Rev. Lett. **116**, 120401 (2016), `https://arxiv.org/abs/1509.03968`.
3. T. Kuwahara, T. Mori, and K. Saito, *Floquet-Magnus theory and generic transient dynamics in periodically driven many-body quantum systems*, Ann. Phys. **367**, 96–124 (2016), `https://arxiv.org/abs/1508.05797`.
4. D. A. Abanin, W. De Roeck, W. W. Ho, and F. Huveneers, *A rigorous theory of many-body prethermalization for periodically driven and closed quantum systems*, Commun. Math. Phys. **354**, 809–827 (2017), `https://arxiv.org/abs/1509.05386`.
5. D. A. Abanin, W. De Roeck, W. W. Ho, and F. Huveneers, *Effective Hamiltonians, prethermalization, and slow energy absorption in periodically driven many-body systems*, Phys. Rev. B **95**, 014112 (2017), `https://arxiv.org/abs/1510.03405`.
6. W. W. Ho and W. De Roeck, *A Rigorous Theory of Prethermalization without Temperature*, `https://arxiv.org/abs/2011.14583` (2020).
7. P. Sala, T. Rakovszky, R. Verresen, M. Knap, and F. Pollmann, *Ergodicity-breaking arising from Hilbert space fragmentation in dipole-conserving Hamiltonians*, Phys. Rev. X **10**, 011047 (2020), `https://arxiv.org/abs/1904.04266`.
8. W. De Roeck and V. Verreet, *Very slow heating for weakly driven quantum many-body systems*, `https://arxiv.org/abs/1911.01998` (2019).
