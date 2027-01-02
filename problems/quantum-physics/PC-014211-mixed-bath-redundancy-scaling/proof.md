# Complete Characterization of Mixed-Bath Redundancy Scaling at Large System Entropy (`PC-14211`)

## 1. Problem Setup, Calibrations, and Summary of Main Results

We give a complete, self-contained resolution of **PC-14211** (*Redundancy scaling in a partly mixed environment at large system entropy*), posed from Zurek (2022, §4.2.3, Eqs. (4.33c–d)) and motivated by Zwolak, Quan, and Zurek (2009, 2010). Throughout, all entropies are measured in nats: $H(\rho) = S(\rho) = -\operatorname{Tr}(\rho \ln \rho)$, with binary entropy $h_2(u) = -u\ln u - (1-u)\ln(1-u)$ for $u\in[0,1]$ (with $0\ln 0 := 0$).

### 1.1 Physical Model and Notation

Fix a finite local environment dimension $d = d_E \ge 2$ and an orthonormal basis $\{|e_0\rangle, \dots, |e_{d-1}\rangle\}$ of $\mathbb{C}^d$, with $\pi := I/d$ denoting the maximally mixed state on $\mathbb{C}^d$ and $B := \ln d$. Consider a sequence of instances indexed by $n \to \infty$:

1. **System $S = S_n$**: Hilbert space $\mathcal{H}_{S_n}$ with orthonormal pointer basis $\{|s\rangle\}_{s \in \mathcal{S}_n}$, where $\mathcal{S}_n$ may be finite ($|\mathcal{S}_n| = D_n$) or countably infinite. The initial system state $\rho_{S_n}(0)$ may carry arbitrary coherences across pointer states; its pointer-basis diagonal $p_s := \langle s | \rho_{S_n}(0) | s \rangle > 0$ ($\sum_{s\in\mathcal{S}_n} p_s = 1$) defines the post-decoherence pointer entropy
   $$H_n := H(S_n) = -\sum_{s\in\mathcal{S}_n} p_s \ln p_s \longrightarrow \infty.$$
   Define the normalized surprisal random variable $X_n := (-\ln p_S)/H_n$ (where $\mathbb{P}(S = s) = p_s$, so $\mathbb{E}[X_n] = 1$), the clipped entropy profile
   $$L_{H_n}(u) := \sum_{s\in\mathcal{S}_n} p_s \min\big(\ln(1/p_s),\, u\big), \qquad g_{H_n}(t) := \frac{L_{H_n}(t H_n)}{H_n} = \mathbb{E}\big[\min(X_n, t)\big] \in [0, 1],$$
   and, for $\delta \in (0, 1)$ with $c := 1 - \delta$, the unique crossing $t_{H_n}(\delta) := \inf\{t \ge 0 : g_{H_n}(t) \ge 1 - \delta\}$.

2. **Environment $E = E^{(n)} = E_1 \otimes \dots \otimes E_{N_n}$**: $N_n$ noninteracting subsystems of dimension $d$ with $N_n / H_n \to \infty$, initially uncorrelated with $S$ in a product state $\rho_E(0) = \bigotimes_{k=1}^{N_n} \rho_k(0)$, where we compare two experiments under the **same** pure-dephasing unitary:
   - **Pure bath ($h = 0$)**: $\rho_k(0) = \rho_0 := |e_0\rangle\langle e_0|$ for all $k$.
   - **Diagonal mixed bath**: $\rho_k(0) = \rho_{n,k} = \sum_{i=0}^{d-1} \lambda_{n,k,i} |e_i\rangle\langle e_i|$ of entropy $h_{n,k} = S(\rho_{n,k}) \in (0, B)$. In the primary setting of PC-14211, every site has the same diagonal mixed state $\rho_{n,k} = \rho_h = \operatorname{diag}(\lambda_0, \dots, \lambda_{d-1})$ of entropy $h = S(\rho_h) \in (0, B)$; our general theorems also accommodate heterogeneous site spectra $\rho_{n,k}$.

3. **Pure-dephasing interaction**: The same controlled-unitary evolution
   $$U = \sum_{s \in \mathcal{S}_n} |s\rangle\langle s| \otimes \bigotimes_{k=1}^{N_n} U_{k,s}, \qquad U_{k,s} \in \mathrm{U}(d),$$
   acts on $S E$ for both bath inputs. For any fragment $F \subseteq \{1,\dots,N_n\}$ of size $m = |F|$, write
   $$\tau_{k,s}(\rho) := U_{k,s} \rho_k(0) U_{k,s}^\dagger, \qquad \tau_{F,s}(\rho) := \bigotimes_{k\in F} \tau_{k,s}(\rho), \qquad \bar{\tau}_F(\rho) := \sum_{s\in\mathcal{S}_n} p_s \tau_{F,s}(\rho),$$
   and $\bar{\tau}_k(\rho) := \bar{\tau}_{\{k\}}(\rho)$. Let $I(S:F;\rho) := S(\rho_S) + S(\rho_F) - S(\rho_{SF})$ be the post-interaction quantum mutual information.

4. **Typical fragment size and redundancy**: Couple fragment sizes via a uniformly random permutation $\pi$ of $\{1, \dots, N_n\}$, setting $F_m := \{\pi(1), \dots, \pi(m)\}$ (so marginally $F_m$ is uniformly distributed over all $\binom{N_n}{m}$ subsets of size $m$). For $\delta \in (0, 1)$, define
   $$m_\delta(\rho) := \min\big\{m \in \{1, \dots, N_n\} : I(S:F_m;\rho) \ge (1-\delta) H_n\big\}, \qquad R_\delta(\rho) := \frac{N_n}{m_\delta(\rho)},$$
   with $m_\delta(\rho) := \infty$ and $R_\delta(\rho) := 0$ if the set is empty. (All asymptotic statements hold both in probability over the random fragment $F_m$ and for the mean-mutual-information threshold $\bar{m}_\delta(\rho) := \min\{m : \mathbb{E}_{F_m}[I(S:F_m;\rho)] \ge (1-\delta) H_n\}$.) We write $R_\delta(0) := R_\delta(\rho_0)$ and $R_\delta(h) := R_\delta(\rho_h)$.

### 1.2 Two Precisely Distinguished Readings of the Pure-Bath Calibration

The pure-bath calibration in PC-14211 reads: *"at fixed small information deficit $\delta \in (0, 1)$, $R_\delta(0) \sim N \ln(d_E)/H(S)$ as $H(S) \to \infty$."* Because $I(S:F_m;\rho_0) \le m\ln d$ (up to vanishing discord), an ideal balanced bath with a uniform pointer prior gives $m_\delta(0) \sim (1-\delta) H_n / \ln d$, which matches $H_n/\ln d$ up to the factor $1 - \delta$ (dropped in Zurek's Eq. (4.33a–b) for small $\delta$). Consequently, there are two mathematically distinct precise readings of the pure calibration:

- **Calibration I (Small-$\delta$ / Capacity-Saturating Regime)**: Either
  $$\lim_{\delta \to 0^+} \limsup_{n\to\infty} \frac{m_\delta(0)}{H_n/\ln d} = \lim_{\delta \to 0^+} \liminf_{n\to\infty} \frac{m_\delta(0)}{H_n/\ln d} = 1 \quad\text{(in probability)},$$
  or equivalently $m_\delta(0) / \big((1-\delta)H_n/\ln d\big) \xrightarrow{P} 1$ for every $\delta \in (0,1)$ (or $m_{\delta_n}(0)/(H_n/\ln d) \xrightarrow{P} 1$ along slow $\delta_n \to 0^+$).
- **Calibration II (Fixed-$\delta$ Unit-Prefactor Regime)**: Fix a single $\delta \in (0,1)$ and require $m_\delta(0)/(H_n/\ln d) \xrightarrow{P} 1$ (equivalently $R_\delta(0)/(N_n \ln d / H_n) \xrightarrow{P} 1$) at that fixed $\delta$.

We resolve **both** Calibration I and Calibration II completely. Separating them exposes sharp physical and mathematical differences—most notably, Calibration I enforces a universal upper bound $R_\delta(h)/R_\delta(0) \le 1 - h/\ln d$ for all deterministic interactions, whereas Calibration II permits **mixedness-enhanced redundancy** $R_\delta(h) > R_\delta(0)$ in $d \ge 3$.

### 1.3 Overview of Main Results

1. **Model-Free Exact Theory for Arbitrary Deterministic Interactions (Theorems 1–3, §2)**:
   - Without assuming randomness, site types, pairwise independence across pointer labels, or $\ln D_n = O(H_n)$, we establish the exact pure-dephasing identity
     $$I(S:F;\rho) = \sum_{k\in F}(\ln d - h_k) - D\!\left(\bar{\tau}_F(\rho)\,\Big\|\,\pi^{\otimes |F|}\right) + \mathcal{D}(S:F;\rho),$$
     the universal clipped upper bound $\chi(S:F;\rho) \le L_H(\sum_{k\in F}(\ln d - h_k)) + e^{-1}$, universal concavity of $m \mapsto \mathbb{E}_{F_m}[\chi(S:F_m;\rho)]$, and a dimension-free block-pinching decoherence theorem requiring only uniform integrability of $X_n = (-\ln p_S)/H_n$ (allowing $D_n = \infty$).
   - Under **Calibration I** (small-$\delta$ capacity saturation) and good decoherence, pure calibration is equivalent to **$L^1$-AEP** ($X_n \xrightarrow{L^1} 1$) together with asymptotic pure fragment isotropy $\frac{1}{m}D(\bar{\tau}_{F_m}(\rho_0)\|\pi^{\otimes m}) \xrightarrow{P} 0$ for all $x = m/H_n \in (0, 1/\ln d)$. Given Calibration I, the mixed redundancy ratio satisfies the universal model-free bound
     $$\lim_{\delta \to 0^+}\limsup_{n\to\infty} \frac{R_\delta(h)}{R_\delta(0)} \le \left(1 - \frac{h}{\ln d}\right) - \liminf_{n\to\infty} \frac{\bar{D}_1(\rho_h)}{\ln d} \le 1 - \frac{h}{\ln d},$$
     where $\bar{D}_1(\rho_h) := \frac{1}{N_n}\sum_{k=1}^{N_n} D(\bar{\tau}_k(\rho_h)\|\pi)$, and achieves equality $1 - h/\ln d$ **if and only if** both:
     - **(M1) Asymptotic single-site mixed-state isotropy**: $\bar{D}_1(\rho_h) \to 0$ (equivalently $\frac{1}{N_n}\sum_{k=1}^{N_n}\|\bar{\tau}_k(\rho_h) - \pi\|_1 \to 0$), and
     - **(M2) Asymptotic vanishing of intra-fragment total correlation below mixed capacity**: $\frac{1}{m}\mathcal{I}_{\text{tot}}(\bar{\tau}_{F_m}(\rho_h)) \xrightarrow{P} 0$ for every $x = m/H_n \in (0, \frac{1}{\ln d - h})$.
   - Under **Calibration II** (fixed $\delta \in (0,1)$), we prove the universal bound $\limsup R_\delta(h)/R_\delta(0) \le \frac{1}{1-\delta}(1 - \frac{h + \bar{D}_1(\rho_h)}{\ln d})$, the necessary tail bound $\liminf g_{H_n}(1) \ge 1 - \delta$, and an exact two-sided relative-entropy deficit criterion.

2. **General Heterogeneous / Continuous-Type Rate Theory (Theorem 4, §3)**:
   - Extending prior work (Issue `#7045`, which required finitely many site types, identical $\rho_k$, and $\ln D_n = O(H_n)$), we prove $R_\delta(h)/R_\delta(0) \xrightarrow{P} r(\rho_h)/r(\rho_0)$ for arbitrary Borel unitary laws $\{\nu_{n,k}\}_{k=1}^{N_n}$ (including continuous site-type distributions), heterogeneous diagonal states $\rho_{n,k}$, arbitrary initial system coherence, and uniformly integrable surprisal $X_n$ (even $D_n = \infty$). Key tools are an explicit dimension-uniform decoherence bound $1 - \kappa_{n,k} \ge \frac{1}{2}(\chi_{n,k}/(\ln d + 2))^4$, a commuting regularized reference $\tilde{\sigma}_k = (1-\varepsilon)\sigma_k + \varepsilon \pi$, and the universal surprisal variance bound $\operatorname{Var}(-\ln \lambda) \le 4d/e^2$.

3. **Complete Spectral, Channel, and Dimensional Classification (Theorem 5, §4)**:
   - **$d_E = 2$ (Qubits) via a self-contained proof of scalar Mrs. Gerber's Lemma**: In the entire heterogeneous pairwise-independent qubit class (without assuming pure balance), $R_\delta(h)/R_\delta(0) \xrightarrow{P} r(\rho_h)/r(\rho_0) \le 1 - h/\ln 2$, with equality **if and only if** a fraction $1 - o(1)$ of sites satisfy $\mathcal{E}_{n,k}(\rho_0) \in \{\pi\} \cup \{\text{pure states}\}$.
   - **General $d_E \ge 2$ under pure balance $M_0 = \pi$**: Fixed-spectrum criterion $\sum_i \lambda_i M_i = \pi$; automatic validity for isotropic-tail spectra $\rho_h = (1-\eta)|e_0\rangle\langle e_0| + \eta\pi$; universal validity across all diagonal spectra (or all permutations of any fixed nonuniform spectrum) **if and only if** $M_i = \pi$ for all $i = 0, \dots, d-1$ (automatically satisfied by any unitary 1-design / irreducible group representation).
   - **Random diagonal phases and MUBs**: For physical dephasing Hamiltonians $U_{k,s} = \sum_a e^{i\theta_{k,s,a}}|\phi_a\rangle\langle\phi_a|$ with randomized phases and overlap matrix $W_{ai} = \langle \phi_a | e_i\rangle$, universal mixed-bath scaling holds **if and only if** $W$ is a **complex Hadamard matrix** ($|W_{ai}|^2 = 1/d$ for all $a, i$), i.e., $\{|e_i\rangle\}$ and $\{|\phi_a\rangle\}$ are **mutually unbiased bases (MUBs)**—generalizing Zwolak–Quan–Zurek's qubit zero-misalignment condition to all $d \ge 2$.
   - **Shift-type unitaries**: Uniform shifts satisfy $M_i = \pi$ universally; non-uniform shifts in $d \ge 3$ can exhibit **subspace-spreading super-linearity** ($r(\rho_h)/r(\rho_0) = 1/2 > 1 - \ln 2/\ln 3 \approx 0.36907$ on $\mathbb{Z}_3$).

4. **Sharpness and Complete Taxonomy of Failures Beyond Pairwise Independence and Single-Type Balance (Theorems 6–7 & Proposition 8, §5)**:
   - **Deterministic $d_E = 2$ hierarchical qubit counterexample (Theorem 6)**: Dropping pairwise independence across pointer labels breaks the scaling law **already in dimension $d_E = 2$**—refuting the minimality of $d_E = 3$ outside the pairwise-independent class. Our explicit deterministic qubit family achieves exact balance $\bar{\tau}_k(\rho_0) = \bar{\tau}_k(\rho_h) = I/2$ on **every** site, exact zero discord $\mathcal{D}(S:F_m) \equiv 0$, and exact pure capacity saturation $\min(x, 1)$, yet yields a sharp phase transition in $\delta$ and limiting ratio $\lim_{\delta\to 0^+} R_\delta(h)/R_\delta(0) = \frac{h_2(\gamma*q) - h_2(q)}{h_2(\gamma)} < 1 - h/\ln 2$, which can be made **arbitrarily close to $0$** by varying the sparsity parameter $b$. This proves Condition (M2) is genuinely independent of Condition (M1) and of pure calibration.
   - **Mixedness-enhanced Quantum Darwinism in $d_E \ge 3$ (Theorem 7)**: Under Calibration II (fixed $\delta \in (0,1)$), dark-subspace waking yields $R_\delta(h)/R_\delta(0) > 1 - h/\ln d$ and even **$R_\delta(h) > R_\delta(0)$** whenever $h < \delta\ln(d-1)$. We also demonstrate complete redundancy collapse ($R_\delta(h) = 0$ at $h = \ln(d-1) < \ln d$ for $\delta \ge 1 - \ln(d-1)/\ln d$) and cross-type cancellation (exact $1 - h/\ln d$ ratio when no site type is mixed-balanced).
   - **Infinite-dimensional and heavy-tailed pointers (Proposition 8)**: Geometric pointers ($D = \infty$) satisfy $L^1$-AEP and Theorem 4, whereas super-exponential heavy tails ($\ln D_H = H\ln H$) violate $L^1$-AEP and break even the pure calibration under an ideal Haar-random bath.

---

## 2. Model-Free Exact Theory for Arbitrary Deterministic Interactions

### Theorem 1 (Exact Pure-Dephasing Identity, Universal Clipped Bound, and Universal Concavity)

*Let $S$ have finite or countably infinite pointer basis $\{|s\rangle\}_{s\in\mathcal{S}}$, arbitrary initial state $\rho_S(0)$ with pointer diagonal $p_s = \langle s|\rho_S(0)|s\rangle$ of finite entropy $H(S) = -\sum_s p_s \ln p_s < \infty$, and product bath $\rho_E(0) = \bigotimes_{k=1}^N \rho_k(0)$ on $(\mathbb{C}^d)^{\otimes N}$ with entropies $h_k = S(\rho_k(0))$. Under any deterministic pure-dephasing unitary $U = \sum_s |s\rangle\langle s| \otimes \bigotimes_{k=1}^N U_{k,s}$ and for every fragment $F \subseteq \{1,\dots,N\}$ of size $m = |F|$:*

1. *(Exact identity)*
   $$I(S:F;\rho) = \chi(S:F;\rho) + \mathcal{D}(S:F;\rho) = \sum_{k\in F}(\ln d - h_k) - D\!\left(\bar{\tau}_F(\rho)\,\Big\|\,\pi^{\otimes m}\right) + \mathcal{D}(S:F;\rho), \tag{1}$$
   *where $\chi(S:F;\rho) := S(\bar{\tau}_F(\rho)) - \sum_{k\in F} h_k$ is the Holevo quantity,*
   $$D\!\left(\bar{\tau}_F(\rho)\,\Big\|\,\pi^{\otimes m}\right) = \sum_{k\in F} D\!\left(\bar{\tau}_k(\rho)\,\Big\|\,\pi\right) + \mathcal{I}_{\mathrm{tot}}\!\left(\bar{\tau}_F(\rho)\right) \ge 0, \qquad \mathcal{I}_{\mathrm{tot}}(\omega_F) := \sum_{k\in F} S(\omega_k) - S(\omega_F) \ge 0, \tag{2}$$
   *and the quantum discord term satisfies*
   $$0 \le \mathcal{D}(S:F;\rho) = S(\rho_S^E) - S(\rho_S^{E\setminus F}) \le H(S) - S(\rho_S^{E\setminus F}) = D\!\left(\rho_S^{E\setminus F}\,\Big\|\,\Delta(\rho_S(0))\right), \tag{3}$$
   *with $\rho_S^A := \sum_{s,t} (\rho_S(0))_{st}\gamma_A(s,t)|s\rangle\langle t|$, $\gamma_A(s,t) := \prod_{k\in A}\operatorname{Tr}(U_{k,s}\rho_k(0)U_{k,t}^\dagger)$, and $\Delta(X) := \sum_s X_{ss}|s\rangle\langle s|$.*

2. *(Universal clipped-profile upper bound)*
   $$\chi(S:F;\rho) \le L_H\!\left(\sum_{k\in F}(\ln d - h_k)\right) + e^{-1}. \tag{4}$$

3. *(Universal concavity)* *For a uniformly random fragment $F_m$ of size $m$, the mean Holevo information $\bar{\chi}(m;\rho) := \mathbb{E}_{F_m}[\chi(S:F_m;\rho)]$ is non-decreasing and concave on $m \in \{0, 1, \dots, N\}$.*

**Proof.**
*(1)* After $U$, $\rho_{SE} = \sum_{s,t} (\rho_S(0))_{st} |s\rangle\langle t| \otimes \bigotimes_{k=1}^N U_{k,s}\rho_k(0)U_{k,t}^\dagger$. Tracing out $E\setminus F$ gives
$$\rho_{SF} = \sum_{s,t} (\rho_S(0))_{st} \gamma_{E\setminus F}(s,t) |s\rangle\langle t| \otimes \bigotimes_{k\in F} U_{k,s}\rho_k(0)U_{k,t}^\dagger,$$
with marginals $\rho_S = \rho_S^E$ and $\rho_F = \bar{\tau}_F(\rho)$ (using $\gamma_{E\setminus F}(s,s) = 1$). Apply the controlled unitary $W_F := \sum_s |s\rangle\langle s| \otimes \bigotimes_{k\in F} U_{k,s}^\dagger$ on $\mathcal{H}_S \otimes \mathcal{H}_F$:
$$W_F \rho_{SF} W_F^\dagger = \sum_{s,t} (\rho_S(0))_{st}\gamma_{E\setminus F}(s,t) |s\rangle\langle t| \otimes \bigotimes_{k\in F} \big(U_{k,s}^\dagger U_{k,s}\rho_k(0) U_{k,t}^\dagger U_{k,t}\big) = \rho_S^{E\setminus F} \otimes \bigotimes_{k\in F}\rho_k(0).$$
By unitary invariance and additivity of von Neumann entropy (valid also for countable $\mathcal{S}$ with $H(S) < \infty$, since $\rho_S^A$ is obtained from $\rho_S(0)$ by a unital channel so $S(\rho_S^A) \le H(S) < \infty$),
$$S(\rho_{SF}) = S(\rho_S^{E\setminus F}) + \sum_{k\in F} h_k.$$
Hence $I(S:F;\rho) = S(\rho_S^E) + S(\bar{\tau}_F(\rho)) - S(\rho_S^{E\setminus F}) - \sum_{k\in F} h_k = \chi(S:F;\rho) + [S(\rho_S^E) - S(\rho_S^{E\setminus F})]$. Since $D(\bar{\tau}_F(\rho)\|\pi^{\otimes m}) = m\ln d - S(\bar{\tau}_F(\rho))$ and $\sum_{k\in F} D(\bar{\tau}_k(\rho)\|\pi) = m\ln d - \sum_{k\in F} S(\bar{\tau}_k(\rho))$, equations (1) and (2) follow immediately, with $\mathcal{I}_{\text{tot}}(\bar{\tau}_F(\rho)) \ge 0$ by subadditivity of von Neumann entropy. Finally, $\rho_S^E = \Phi_F(\rho_S^{E\setminus F})$ where $\Phi_F(X) := \operatorname{Tr}_F[U_{SF}(X\otimes\rho_F(0))U_{SF}^\dagger]$ is unital CPTP ($\Phi_F(I_S) = I_S$), and $\Delta(\rho_S(0)) = \Delta(\rho_S^E)$ is also obtained by a unital CPTP pinching, yielding $S(\rho_S^{E\setminus F}) \le S(\rho_S^E) \le H(S)$ and (3).

*(2)* Let $C := \sum_{k\in F}(\ln d - h_k)$, $\mathcal{A} := \{s : -\ln p_s \le C\}$, $\mathcal{B} := \{s : -\ln p_s > C\}$, and $q := \sum_{s\in\mathcal{A}} p_s = 1 - \bar{q}$. Consider the classical-quantum state $\omega_{SZF} = \sum_s p_s |s\rangle\langle s| \otimes |\mathbf{1}_{s\in\mathcal{B}}\rangle\langle\mathbf{1}_{s\in\mathcal{B}}| \otimes \tau_{F,s}(\rho)$. Since $Z = \mathbf{1}_{S\in\mathcal{B}}$ is a function of $S$, the chain rule gives
$$\chi(S:F;\rho) = I(S, Z : F) = I(Z : F) + I(S : F \mid Z) \le H(Z) + q\, I(S:F \mid S\in\mathcal{A}) + \bar{q}\, I(S:F \mid S\in\mathcal{B}).$$
On $\mathcal{A}$, $I(S:F \mid S\in\mathcal{A}) \le H(S \mid S\in\mathcal{A}) = q^{-1}\sum_{s\in\mathcal{A}} p_s \ln(1/p_s) - \ln(1/q)$. On $\mathcal{B}$, $I(S:F \mid S\in\mathcal{B}) = S(\bar{\tau}_{F|\mathcal{B}}) - \sum_{k\in F} h_k \le m\ln d - \sum_{k\in F} h_k = C$ (with empty classes contributing $0$). Adding these bounds and observing that $H(Z) - q\ln(1/q) = \bar{q}\ln(1/\bar{q}) \le e^{-1}$ (since $\max_{u\in[0,1]} u\ln(1/u) = e^{-1}$) yields
$$\chi(S:F;\rho) \le \sum_{s\in\mathcal{A}} p_s \ln(1/p_s) + \bar{q} C + e^{-1} = L_H(C) + e^{-1}.$$

*(3)* Couple $F_r = \{\pi(1),\dots,\pi(r)\}$ via a uniformly random permutation $\pi$ of $\{1,\dots,N\}$. For $0 \le m \le N-1$,
$$\Delta_m := \bar{\chi}(m+1;\rho) - \bar{\chi}(m;\rho) = \mathbb{E}\big[S(\bar{\tau}_{F_m \cup \{\pi(m+1)\}}) - S(\bar{\tau}_{F_m}) - h_{\pi(m+1)}\big] = \mathbb{E}\big[I(S : E_{\pi(m+1)} \mid F_m)\big] \ge 0$$
by data processing / strong subadditivity of the c-q state $\sum_s p_s |s\rangle\langle s| \otimes \tau_{E,s}$. For $1 \le m \le N-1$, exchangeability of $(\pi(1),\dots,\pi(m+1))$ allows swapping $\pi(m)$ and $\pi(m+1)$ inside $\Delta_{m-1}$, giving
$$\Delta_{m-1} - \Delta_m = \mathbb{E}\big[S(E_{\pi(m+1)} \mid F_{m-1}) - S(E_{\pi(m+1)} \mid F_{m-1} \cup \{\pi(m)\})\big] = \mathbb{E}\big[I(E_{\pi(m+1)} : E_{\pi(m)} \mid F_{m-1})\big] \ge 0$$
by strong subadditivity of von Neumann entropy. $\square$

---

### Theorem 2 (Dimension-Free Decoherence Control via Block Pinching)

*For any system $S_n$ (finite or countably infinite $\mathcal{S}_n$) with pointer entropy $H_n < \infty$, any threshold $M > 0$, and $\mathcal{T}_M := \{s \in \mathcal{S}_n : -\ln p_s \le M H_n\}$, we have $|\mathcal{T}_M| \le e^{M H_n}$ and, for every fragment $F \subseteq \{1,\dots,N_n\}$,*
$$0 \le \frac{\mathcal{D}(S:F;\rho)}{H_n} \le \frac{1}{H_n}\sum_{s\notin \mathcal{T}_M} p_s \ln\frac{1}{p_s} + \frac{M}{2}\sum_{\substack{s,t\in\mathcal{T}_M\\ s\neq t}}\sqrt{p_s p_t}\,|\gamma_{E\setminus F}(s,t)| + \frac{2\ln 2}{H_n}. \tag{5}$$
*Consequently, if the normalized surprisals $\{X_n = (-\ln p_S)/H_n\}$ are uniformly integrable, i.e.,*
$$\lim_{M\to\infty}\limsup_{n\to\infty}\frac{1}{H_n}\sum_{s: -\ln p_s > M H_n} p_s\ln\frac{1}{p_s} = 0, \tag{6}$$
*and for every fixed $M > 0$, $\sup_{s\neq t \in \mathcal{T}_M} \mathbb{E}[|\gamma_{E\setminus F_m}(s,t)|] \le e^{-c_0 N_n}$ for some $c_0 > 0$ (or $|\gamma_{E\setminus F_m}(s,t)| \le e^{-c_0 N_n}$ w.h.p. uniformly on $\mathcal{T}_M$), then $N_n / H_n \to \infty$ implies $\mathcal{D}(S:F_m;\rho)/H_n \xrightarrow{P} 0$ (and in $L^1$) for arbitrary initial system coherence $\rho_{S_n}(0)$ without any upper bound on $\ln|\mathcal{S}_n|$.*

**Proof.**
Since $p_s \ge e^{-M H_n}$ on $\mathcal{T}_M$ and $\sum_{s\in\mathcal{T}_M} p_s \le 1$, we have $|\mathcal{T}_M| \le e^{M H_n}$. Write $\omega := \rho_S^{E\setminus F}$, let $P := \sum_{s\in\mathcal{T}_M} |s\rangle\langle s|$ and $P_\perp := I - P$, and set $q := \operatorname{Tr}(P\omega) = \sum_{s\in\mathcal{T}_M} p_s$, $\bar{q} := 1 - q$. Consider the binary block-pinching $\mathcal{P}(\omega) := P\omega P + P_\perp \omega P_\perp = \frac{1}{2}\omega + \frac{1}{2} Z\omega Z$, where $Z := 2P - I$ is unitary. By concavity and the binary mixing upper bound for von Neumann entropy, $S(\mathcal{P}(\omega)) - S(\omega) \le \ln 2$. Writing $\omega_{\mathcal{T}} := q^{-1} P\omega P$ (supported on $\mathcal{T}_M$) and $\omega_{\mathcal{T}^c} := \bar{q}^{-1} P_\perp \omega P_\perp$ (with $S(\omega_{\mathcal{T}^c}) \ge 0$), we obtain
$$S(\omega) \ge S(\mathcal{P}(\omega)) - \ln 2 = h_2(q) + q S(\omega_{\mathcal{T}}) + \bar{q} S(\omega_{\mathcal{T}^c}) - \ln 2 \ge h_2(q) + q S(\omega_{\mathcal{T}}) - \ln 2.$$
By the exact grouping identity $H_n = h_2(q) + q H(\mathbf{p}_{\mathcal{T}}) + \bar{q} H(\mathbf{p}_{\mathcal{T}^c})$ (where $\mathbf{p}_{\mathcal{T}} := q^{-1}(p_s)_{s\in\mathcal{T}_M}$ and $\mathbf{p}_{\mathcal{T}^c} := \bar{q}^{-1}(p_s)_{s\notin\mathcal{T}_M}$), subtracting yields
$$H_n - S(\omega) \le q\big(H(\mathbf{p}_{\mathcal{T}}) - S(\omega_{\mathcal{T}})\big) + \bar{q} H(\mathbf{p}_{\mathcal{T}^c}) + \ln 2.$$
Note that $\bar{q} H(\mathbf{p}_{\mathcal{T}^c}) = \sum_{s\notin\mathcal{T}_M} p_s\ln(1/p_s) - \bar{q}\ln(1/\bar{q}) \le \sum_{s\notin\mathcal{T}_M} p_s\ln(1/p_s)$. For the $\mathcal{T}_M$-block, if $|\mathcal{T}_M| \le 1$ then $H(\mathbf{p}_{\mathcal{T}}) - S(\omega_{\mathcal{T}}) = 0$; otherwise let $T_M := \frac{1}{2}\|\omega_{\mathcal{T}} - \Delta(\omega_{\mathcal{T}})\|_1 \in [0, 1]$. By the sharp Audenaert continuity inequality (Audenaert 2007, `quant-ph/0610146`; Winter 2016, `1507.07775`),
$$H(\mathbf{p}_{\mathcal{T}}) - S(\omega_{\mathcal{T}}) \le T_M \ln(|\mathcal{T}_M| - 1) + h_2(T_M) \le T_M \ln|\mathcal{T}_M| + \ln 2 \le T_M M H_n + \ln 2.$$
Moreover, since $|(\rho_{S_n}(0))_{st}| \le \sqrt{p_s p_t}$ by positivity of $\rho_{S_n}(0)$ and $\||s\rangle\langle t|\|_1 = 1$,
$$q T_M = \frac{1}{2}\big\|P(\omega - \Delta(\omega))P\big\|_1 \le \frac{1}{2}\sum_{\substack{s,t\in\mathcal{T}_M\\ s\neq t}} \sqrt{p_s p_t}\,|\gamma_{E\setminus F}(s,t)|.$$
Combining with (3) and $q\ln 2 \le \ln 2$ establishes (5). Finally, by Cauchy–Schwarz, $\sum_{s,t\in\mathcal{T}_M} \sqrt{p_s p_t} = (\sum_{s\in\mathcal{T}_M}\sqrt{p_s})^2 \le |\mathcal{T}_M|\sum_{s\in\mathcal{T}_M} p_s \le e^{M H_n}$, so under the exponential decay hypothesis $\mathbb{E}[q T_M] \le \frac{1}{2} e^{M H_n - c_0 N_n} \to 0$ for every fixed $M > 0$ since $N_n/H_n \to \infty$. Letting $n \to \infty$ followed by $M \to \infty$ via (6) gives $\mathbb{E}[\mathcal{D}(S:F_m;\rho)/H_n] \to 0$. $\square$

---

### Theorem 3 (Model-Free Necessary and Sufficient Criterion for Arbitrary Deterministic Interactions)

*Let $(S_n, E^{(n)}, U^{(n)})$ be an arbitrary sequence of deterministic pure-dephasing systems with fixed $d \ge 2$, $H_n \to \infty$, $N_n/H_n \to \infty$, and fixed diagonal mixed bath $\rho_h$ of entropy $h \in (0, \ln d)$. Assume good decoherence: $\mathcal{D}(S:F_{\lfloor x H_n\rfloor};\rho)/H_n \xrightarrow{P} 0$ for $\rho \in \{\rho_0, \rho_h\}$ and every fixed $x > 0$. Write $\bar{D}_1(\rho) := \frac{1}{N_n}\sum_{k=1}^{N_n} D(\bar{\tau}_k(\rho)\|\pi)$.*

**(A) Small-$\delta$ / Capacity-Saturating Regime (Calibration I):**

1. *(Characterization of Pure Calibration)* The pure-bath calibration $\lim_{\delta\to 0^+}\lim_{n\to\infty} \frac{m_\delta(0)}{H_n/\ln d} = 1$ (in probability) holds **if and only if** both:
   - **(P1) $L^1$-AEP of the pointer distribution**: $\mathbb{E}[|X_n - 1|] = 2(1 - g_{H_n}(1)) \to 0$ (equivalently $g_{H_n}(1) \to 1$, i.e., $g_{H_n}(t) \to \min(t, 1)$ uniformly on $[0,\infty)$); and
   - **(P2) Asymptotic pure fragment isotropy below capacity**: for every $x \in (0, 1/\ln d)$, $\frac{1}{m} D(\bar{\tau}_{F_m}(\rho_0)\|\pi^{\otimes m}) \xrightarrow{P} 0$ with $m = \lfloor x H_n\rfloor$ (which in particular forces $\bar{D}_1(\rho_0) \to 0$ and $\frac{1}{m}\mathcal{I}_{\mathrm{tot}}(\bar{\tau}_{F_m}(\rho_0)) \xrightarrow{P} 0$).
   *(Under (P1)–(P2), in fact $m_\delta(0)/((1-\delta)H_n/\ln d) \xrightarrow{P} 1$ for every $\delta \in (0, 1)$.)*

2. *(Universal Model-Free Upper Bound)* Under Calibration I, for every deterministic interaction and every diagonal $\rho_h$ of entropy $h \in (0, \ln d)$,
   $$\lim_{\delta\to 0^+}\limsup_{n\to\infty} \frac{R_\delta(h)}{R_\delta(0)} \le \left(1 - \frac{h}{\ln d}\right) - \liminf_{n\to\infty} \frac{\bar{D}_1(\rho_h)}{\ln d} \le 1 - \frac{h}{\ln d} \qquad \text{(in probability and for mean thresholds).} \tag{7}$$

3. *(Exact Necessary and Sufficient Condition)* Under Calibration I, the scaling law $\lim_{\delta\to 0^+}\lim_{n\to\infty} R_\delta(h)/R_\delta(0) = 1 - h/\ln d$ (equivalently $R_\delta(h)/R_\delta(0) \xrightarrow{P} 1 - h/\ln d$ for every $\delta \in (0,1)$) holds **if and only if** both:
   - **(M1) Asymptotic single-site mixed-state isotropy**: $\bar{D}_1(\rho_h) = \frac{1}{N_n}\sum_{k=1}^{N_n} D(\bar{\tau}_k(\rho_h)\|\pi) \to 0$ (equivalently $\frac{1}{N_n}\sum_{k=1}^{N_n}\|\bar{\tau}_k(\rho_h) - \pi\|_1 \to 0$); and
   - **(M2) Asymptotic vanishing of intra-fragment total correlation below mixed capacity**: for every $x \in (0, \frac{1}{\ln d - h})$,
     $$\frac{1}{m}\mathcal{I}_{\mathrm{tot}}\!\left(\bar{\tau}_{F_m}(\rho_h)\right) \xrightarrow{P} 0 \qquad (m = \lfloor x H_n \rfloor). \tag{8}$$

**(B) Fixed-$\delta$ Unit-Prefactor Regime (Calibration II):**
*Fix $\delta \in (0, 1)$ and suppose $m_\delta(0)/(H_n/\ln d) \xrightarrow{P} 1$. Then:*

1. *(Universal Upper Bound)* $\limsup_{n\to\infty} R_\delta(h)/R_\delta(0) \le \frac{1}{1-\delta}\left(1 - \frac{h + \bar{D}_1(\rho_h)}{\ln d}\right) \le \frac{1}{1-\delta}(1 - h/\ln d)$ (in probability and for mean thresholds).
2. *(Necessary Pointer Tail Bound)* $\liminf_{n\to\infty} g_{H_n}(1) \ge 1 - \delta$, equivalently $\limsup_{n\to\infty}\mathbb{E}[(X_n - 1)_+] \le \delta$.
3. *(Exact Necessary and Sufficient Condition)* Setting $m_h(x) := \lfloor x H_n / (\ln d - h)\rfloor$, we have $R_\delta(h)/R_\delta(0) \xrightarrow{P} 1 - h/\ln d$ **if and only if** for every $\varepsilon > 0$,
   $$\frac{1}{H_n} D\!\left(\bar{\tau}_{F_{m_h(1+\varepsilon)}}(\rho_h)\,\Big\|\,\pi^{\otimes m_h(1+\varepsilon)}\right) \le \delta + \varepsilon + o_P(1) \quad\text{and}\quad \frac{1}{H_n} D\!\left(\bar{\tau}_{F_{m_h(1-\varepsilon)}}(\rho_h)\,\Big\|\,\pi^{\otimes m_h(1-\varepsilon)}\right) \ge \delta - \varepsilon - o_P(1). \tag{9}$$

**Proof.**
First recall the elementary identity for $X_n = (-\ln p_S)/H_n \ge 0$: since $\mathbb{E}[X_n] = 1$,
$$1 - g_{H_n}(1) = \mathbb{E}\big[(X_n - 1)_+\big] = \mathbb{E}\big[(1 - X_n)_+\big] = \frac{1}{2}\mathbb{E}\big[|X_n - 1|\big].$$
Also note that for any $m \le N_n$, by monotonicity of relative entropy under discarding $m-1$ sites and symmetry of $F_m$,
$$\mathbb{E}_{F_m}\!\left[\frac{1}{m} D(\bar{\tau}_{F_m}(\rho)\|\pi^{\otimes m})\right] \ge \mathbb{E}_{F_m}\!\left[\frac{1}{m}\sum_{k\in F_m} D(\bar{\tau}_k(\rho)\|\pi)\right] = \bar{D}_1(\rho). \tag{10}$$
Moreover, $\frac{1}{m} D(\bar{\tau}_{F_m}(\rho)\|\pi^{\otimes m}) \in [0, \ln d]$ is uniformly bounded, so convergence to $0$ in probability is equivalent to convergence to $0$ in $L^1$.

*Proof of (A1).* ($\Rightarrow$) Suppose $\lim_{\delta\to 0^+}\lim_{n\to\infty} m_\delta(0)/(H_n/\ln d) = 1$ in probability. Fix $\delta \in (0, 1/2)$ and $\varepsilon > 0$. For sufficiently small $\delta$, w.h.p. $m_\delta(0) \le m_+ := \lfloor (1+\varepsilon) H_n/\ln d\rfloor$. By monotonicity of $I(S:F_m;0)$ in $m$, Theorem 1(2), and good decoherence,
$$1 - \delta \le \frac{I(S:F_{m_+};\rho_0)}{H_n} \le g_{H_n}\!\left(\frac{m_+\ln d}{H_n}\right) + o_P(1) \le g_{H_n}(1) + \varepsilon + o_P(1),$$
since $g_{H_n}$ is $1$-Lipschitz. Letting $n\to\infty$, then $\varepsilon\to 0^+$, then $\delta\to 0^+$ yields $\liminf g_{H_n}(1) \ge 1$, hence $g_{H_n}(1) \to 1$, proving (P1). Next, fix any $x \in (0, 1/\ln d)$ and choose any $\eta > 0$; select $\delta \in (0, \min(\eta/2, 1 - x\ln d))$ small enough that $m_\delta(0) \le m_* := \lfloor (1+\eta/2) H_n/\ln d\rfloor$ w.h.p. Since $x < 1/\ln d$, for large $n$ we have $m := \lfloor x H_n\rfloor \le m_\delta(0) \le m_*$. By monotonicity of relative entropy under partial trace (discarding sites from $F_{m_*}$ down to $F_m$), Theorem 1(1), and $I(S:F_{m_*};\rho_0) \ge (1-\delta)H_n$,
$$\frac{1}{H_n} D(\bar{\tau}_{F_m}(\rho_0)\|\pi^{\otimes m}) \le \frac{1}{H_n} D(\bar{\tau}_{F_{m_*}}(\rho_0)\|\pi^{\otimes m_*}) \le \frac{m_*\ln d}{H_n} - (1-\delta) + o_P(1) \le \eta + o_P(1).$$
Since $\eta > 0$ is arbitrary, $\frac{1}{m} D(\bar{\tau}_{F_m}(\rho_0)\|\pi^{\otimes m}) \xrightarrow{P} 0$, proving (P2). By (2) and (10), this forces $\bar{D}_1(\rho_0) \to 0$ and $\frac{1}{m}\mathcal{I}_{\text{tot}}(\bar{\tau}_{F_m}(\rho_0)) \xrightarrow{P} 0$.

($\Leftarrow$) Suppose (P1) and (P2) hold. Fix any $\delta \in (0,1)$ and $0 < \eta < \min(\delta, 1-\delta)$. Set $m_\pm := \lfloor (1-\delta\pm\eta) H_n/\ln d\rfloor$. At $m_-$, Theorem 1(1) gives $I(S:F_{m_-};\rho_0)/H_n \le 1 - \delta - \eta + o_P(1) < 1 - \delta$, so $m_\delta(0) > m_-$ w.h.p. At $m_+$, since $1 - \delta + \eta < 1$, (P2) gives $D(\bar{\tau}_{F_{m_+}}(\rho_0)\|\pi^{\otimes m_+})/H_n \xrightarrow{P} 0$, so Theorem 1(1) yields $I(S:F_{m_+};\rho_0)/H_n = 1 - \delta + \eta - o_P(1) > 1 - \delta$, hence $m_\delta(0) \le m_+$ w.h.p. Since $\eta$ is arbitrary, $m_\delta(0)/((1-\delta)H_n/\ln d) \xrightarrow{P} 1$ for every $\delta \in (0,1)$, implying Calibration I. (Note that (P2) alone already gives this!)

*Proof of (A2) and (A3).* For any $\rho_h$ and any $m = \lfloor x H_n\rfloor$, the sample mean $\frac{1}{m}\sum_{k\in F_m} D(\bar{\tau}_k(\rho_h)\|\pi)$ has mean $\bar{D}_1(\rho_h)$ and variance at most $(\ln d)^2/m \to 0$ (hypergeometric sampling without replacement has variance no larger than i.i.d. sampling). By Theorem 1(1) and (2),
$$\frac{I(S:F_m;\rho_h)}{H_n} = \frac{m(\ln d - h)}{H_n} - \frac{m}{H_n}\left(\bar{D}_1(\rho_h) + o_P(1)\right) - \frac{1}{H_n}\mathcal{I}_{\text{tot}}(\bar{\tau}_{F_m}(\rho_h)) + o_P(1) \le x\big(\ln d - h - \bar{D}_1(\rho_h)\big) + o_P(1).$$
For $I(S:F_m;\rho_h) \ge (1-\delta)H_n$ to hold w.h.p., we must have $m_\delta(h)/H_n \ge \frac{1-\delta}{\ln d - h - \bar{D}_1(\rho_h)} - o_P(1)$. Combining with $m_\delta(0)/H_n = (1-\delta + o_P(1))/\ln d$ (which holds by (A1) for every $\delta \in (0,1)$ under Calibration I) gives
$$\frac{R_\delta(h)}{R_\delta(0)} = \frac{m_\delta(0)}{m_\delta(h)} \le \frac{\ln d - h - \bar{D}_1(\rho_h)}{\ln d} + o_P(1),$$
proving (7). For (A3), the exact same bracketing proof as in (A1) applied to $\rho_h$ at $m_\pm := \lfloor (1-\delta\pm\eta) H_n / (\ln d - h)\rfloor$ shows that $m_\delta(h)/((1-\delta)H_n/(\ln d - h)) \xrightarrow{P} 1$ for every $\delta \in (0,1)$ (equivalently $\lim_{\delta\to 0^+}\lim_{n\to\infty} R_\delta(h)/R_\delta(0) = 1 - h/\ln d$) holds if and only if $\frac{1}{m} D(\bar{\tau}_{F_m}(\rho_h)\|\pi^{\otimes m}) \xrightarrow{P} 0$ for every $x \in (0, \frac{1}{\ln d - h})$. By the decomposition (2) and non-negativity of both terms, $\frac{1}{m} D(\bar{\tau}_{F_m}(\rho_h)\|\pi^{\otimes m}) \xrightarrow{P} 0$ holds if and only if both $\frac{1}{m}\sum_{k\in F_m} D(\bar{\tau}_k(\rho_h)\|\pi) \xrightarrow{P} 0$ (which is equivalent to $\bar{D}_1(\rho_h) \to 0$ by the hypergeometric variance bound, and to $\frac{1}{N_n}\sum_k \|\bar{\tau}_k(\rho_h)-\pi\|_1 \to 0$ by Pinsker's inequality $\frac{1}{2}\|\tau-\pi\|_1^2 \le D(\tau\|\pi)$ and Audenaert continuity $D(\tau\|\pi) \le \frac{1}{2}\|\tau-\pi\|_1\ln d + h_2(\frac{1}{2}\|\tau-\pi\|_1)$) and $\frac{1}{m}\mathcal{I}_{\text{tot}}(\bar{\tau}_{F_m}(\rho_h)) \xrightarrow{P} 0$.

*Proof of (B).* At fixed $\delta \in (0,1)$ with $m_\delta(0)/H_n \xrightarrow{P} 1/\ln d$: (B1) follows immediately from $m_\delta(h)/H_n \ge \frac{1-\delta}{\ln d - h - \bar{D}_1(\rho_h)} - o_P(1)$ proven above; (B2) follows from Theorem 1(2) at $m = \lfloor (1+\varepsilon)H_n/\ln d\rfloor$ letting $\varepsilon \to 0^+$; and (B3) follows directly from Theorem 1(1), since $m_\delta(h)/H_n \xrightarrow{P} (\ln d - h)^{-1}$ is equivalent to $I(S:F_{m_h(1+\varepsilon)};\rho_h) \ge (1-\delta)H_n$ and $I(S:F_{m_h(1-\varepsilon)};\rho_h) < (1-\delta)H_n$ w.h.p. for every $\varepsilon > 0$, which via (1) rewrites verbatim as (9). Finally, all statements carry over to the mean-mutual-information threshold $\bar{m}_\delta(\rho)$ because $0 \le I(S:F_m;\rho)/H_n \le 2$ (by Araki–Lieb and $S(\rho_S^E) \le H_n$), so convergence in probability implies convergence in mean by bounded convergence. $\square$

---

## 3. General Heterogeneous / Continuous-Type Rate Theory

We now remove the finite-type, identical-$\rho_k$, and $\ln D_n = O(H_n)$ restrictions of earlier analyses by proving an exact rate theorem for arbitrary Borel site-unitary laws $\{\nu_{n,k}\}_{k=1}^{N_n}$ and heterogeneous diagonal bath states $\rho_{n,k}$.

### Lemma 3.1 (Explicit Universal Decoherence Exponent Bound)

*Let $\nu$ be any Borel probability measure on $\mathrm{U}(d)$ and $\rho$ any density operator on $\mathbb{C}^d$. Set $\sigma := \int U\rho U^\dagger\,d\nu(U)$, $\chi := S(\sigma) - S(\rho) \ge 0$, and $\kappa := \iint |\operatorname{Tr}(U\rho V^\dagger)|\,d\nu(U)\,d\nu(V) \in [0, 1]$. Then*
$$1 - \kappa \ge \frac{1}{2}\left(\frac{\chi}{\ln d + 2}\right)^4. \tag{11}$$

**Proof.**
For any $U, V \in \mathrm{U}(d)$, put $A := U\sqrt{\rho}$ and $B := V\sqrt{\rho}$, so $\|A\|_2 = \|B\|_2 = 1$ and $\langle B, A\rangle_{\mathrm{HS}} = \operatorname{Tr}(U\rho V^\dagger)$. Choose $\theta \in \mathbb{R}$ so that $e^{i\theta}\langle B, A\rangle_{\mathrm{HS}} = |\operatorname{Tr}(U\rho V^\dagger)|$. Then
$$\|e^{i\theta} A - B\|_2^2 = \|A\|_2^2 + \|B\|_2^2 - 2|\operatorname{Tr}(U\rho V^\dagger)| = 2\big(1 - |\operatorname{Tr}(U\rho V^\dagger)|\big).$$
Since $U\rho U^\dagger - V\rho V^\dagger = (e^{i\theta}A)(e^{i\theta}A)^\dagger - BB^\dagger = (e^{i\theta}A - B)(e^{i\theta}A)^\dagger + B(e^{i\theta}A - B)^\dagger$, the triangle inequality and Schatten Cauchy–Schwarz ($\|XY\|_1 \le \|X\|_2 \|Y\|_2$) give
$$\|U\rho U^\dagger - V\rho V^\dagger\|_1 \le 2\|e^{i\theta} A - B\|_2 = 2\sqrt{2\big(1 - |\operatorname{Tr}(U\rho V^\dagger)|\big)}.$$
Let $T := \frac{1}{2}\int \|U\rho U^\dagger - \sigma\|_1\,d\nu(U) \in [0, 1]$. By convexity of $\|\cdot\|_1$ and Jensen's inequality on $\sqrt{\cdot}$,
$$T \le \frac{1}{2}\iint \|U\rho U^\dagger - V\rho V^\dagger\|_1\,d\nu(U)\,d\nu(V) \le \sqrt{2(1 - \kappa)}.$$
Next, for every $x \in [0, 1]$ we have $h_2(x) \le 2\sqrt{x}$: indeed $\max_{x\in(0,1]}(-\sqrt{x}\ln x) = 2/e < 1$ (attained at $x = e^{-2}$), and $g(x) := x + (1-x)\ln(1-x)$ satisfies $g(0)=0$ and $g'(x) = -\ln(1-x) \ge 0$, so $-(1-x)\ln(1-x) \le x \le \sqrt{x}$. Applying Audenaert's bound pointwise to $S(\sigma) - S(U\rho U^\dagger)$ with $t_U := \frac{1}{2}\|U\rho U^\dagger - \sigma\|_1 \in [0,1]$ and using concavity of $t \mapsto t\ln d + 2\sqrt{t}$,
$$\chi = \int \big[S(\sigma) - S(U\rho U^\dagger)\big]\,d\nu(U) \le \int (t_U\ln d + 2\sqrt{t_U})\,d\nu(U) \le T\ln d + 2\sqrt{T} \le (\ln d + 2)\sqrt{T},$$
since $T \le \sqrt{T}$. Substituting $T \le \sqrt{2(1-\kappa)}$ gives $\chi \le (\ln d + 2)(2(1-\kappa))^{1/4}$, which rearranges to (11). $\square$

### Lemma 3.2 (Deterministic Two-Sided Fragment Estimate)

*For any fragment $F$, any pointer distribution $(p_s)$, any states $\tau_s$ with mixture $\bar{\tau} = \sum_s p_s\tau_s$, any full-rank reference state $\tilde{\sigma}$ on $\mathcal{H}_F$, any $C \ge 0$, and arbitrary effects $0 \le A_s \le I$ (not required to form a single POVM), define*
$$\Delta := \sum_s p_s \big|D(\tau_s \| \tilde{\sigma}) - C\big|, \qquad e := \sum_s p_s\big(1 - \operatorname{Tr}(A_s\tau_s)\big), \qquad b := \sum_{s\neq t} p_s p_t \operatorname{Tr}(A_s\tau_t).$$
*Then*
$$L_H(C) - Ce - \ln(1 + e^C b) - \ln 2 \;\le\; \chi(S:F) \;\le\; L_H(C) + \Delta + e^{-1}. \tag{12}$$

**Proof.**
*Upper bound:* In the proof of Theorem 1(2) with $\mathcal{A} = \{s: -\ln p_s \le C\}$ and $\mathcal{B} = \{s: -\ln p_s > C\}$, bound the $\mathcal{B}$-term by Donald's identity:
$$\bar{q}\, I(S:F\mid S\in\mathcal{B}) = \sum_{s\in\mathcal{B}} p_s D(\tau_s\|\tilde{\sigma}) - \bar{q} D(\bar{\tau}_{\mathcal{B}}\|\tilde{\sigma}) \le \sum_{s\in\mathcal{B}} p_s D(\tau_s\|\tilde{\sigma}) \le \bar{q} C + \Delta.$$
Adding the $\mathcal{A}$ and $H(Z)$ terms (with $H(Z) - q\ln(1/q) = \bar{q}\ln(1/\bar{q}) \le e^{-1}$) gives $\chi(S:F) \le L_H(C) + \Delta + e^{-1}$.

*Lower bound:* For each $s$, let $a_s := \operatorname{Tr}(A_s\tau_s) \in [0,1]$, $b_s := \sum_{t\neq s} p_t \operatorname{Tr}(A_s\tau_t) \ge 0$, $q_s := \operatorname{Tr}(A_s\bar{\tau}) = p_s a_s + b_s$, and $\ell_s := \min(\ln(1/p_s), C) \in [0, C]$. Note $p_s \le e^{-\ell_s}$ and $1 \le e^{C - \ell_s}$, so $q_s \le p_s + b_s \le e^{-\ell_s}(1 + e^C b_s)$. If $q_s = 0$, then $a_s = 0$ and $D(\tau_s\|\bar{\tau}) \ge 0 \ge \ell_s - C(1-a_s) - \ln(1+e^C b_s) - \ln 2$. If $q_s > 0$, data processing of relative entropy under the binary POVM $\{A_s, I-A_s\}$ gives
$$D(\tau_s\|\bar{\tau}) \ge a_s\ln\frac{a_s}{q_s} + (1-a_s)\ln\frac{1-a_s}{1-q_s} = -h_2(a_s) - a_s\ln q_s - (1-a_s)\ln(1-q_s) \ge -a_s\ln q_s - \ln 2.$$
Using $-\ln q_s \ge \ell_s - \ln(1 + e^C b_s)$, $a_s\ell_s = \ell_s - (1-a_s)\ell_s \ge \ell_s - C(1-a_s)$, and $-a_s\ln(1+e^C b_s) \ge -\ln(1+e^C b_s)$, we obtain $D(\tau_s\|\bar{\tau}) \ge \ell_s - C(1-a_s) - \ln(1+e^C b_s) - \ln 2$. Averaging over $p_s$ and applying Jensen's inequality to the concave function $u \mapsto \ln(1 + e^C u)$ yields the lower bound of (12). $\square$

### Theorem 4 (General Heterogeneous / Continuous-Type Rate Theorem)

*Fix $d \ge 2$ and $\delta \in (0, 1)$. Let $S_n$ have pointer entropy $H_n \to \infty$, $N_n/H_n \to \infty$, and uniformly integrable normalized surprisals $X_n = (-\ln p_S)/H_n$ satisfying (6) (for initially diagonal $\rho_{S_n}(0)$ with zero coherence, it suffices that $\lim_{M\to\infty}\limsup_{n\to\infty}(1 - g_{H_n}(M)) < \delta$). For each site $k \in \{1,\dots,N_n\}$, let $\nu_{n,k}$ be an arbitrary Borel probability measure on $\mathrm{U}(d)$ and let $\rho_{n,k}$ be a diagonal mixed state of entropy $h_{n,k} \in [0, \ln d]$ (with $\rho_0 = |e_0\rangle\langle e_0|$ for the pure bath). Draw independent site columns $(U_{k,s})_{s\in\mathcal{S}_n}$ with marginal $\nu_{n,k}$ and **pairwise independence** across distinct pointer labels $s \neq t$, and freeze the array for both bath inputs. Define*
$$\sigma_{n,k}(\rho) := \int_{\mathrm{U}(d)} U \rho_{n,k} U^\dagger\,d\nu_{n,k}(U), \qquad \chi_{n,k}(\rho) := S(\sigma_{n,k}(\rho)) - h_{n,k},$$
*and assume the empirical average rates converge to positive limits:*
$$r(\rho_0) := \lim_{n\to\infty}\frac{1}{N_n}\sum_{k=1}^{N_n} \chi_{n,k}(\rho_0) > 0, \qquad r(\rho_h) := \lim_{n\to\infty}\frac{1}{N_n}\sum_{k=1}^{N_n} \chi_{n,k}(\rho_h) > 0. \tag{13}$$
*Then for every fixed $x > 0$ and $\rho \in \{\rho_0, \rho_h\}$,*
$$\frac{I(S:F_{\lfloor x H_n\rfloor};\rho)}{H_n} - g_{H_n}\big(x\,r(\rho)\big) \xrightarrow{P} 0, \tag{14}$$
*and jointly for both inputs (in probability over interaction and fragment, equivalently for typical fragments of typical fixed arrays, and also for the mean-mutual-information threshold):*
$$\frac{m_\delta(\rho)}{H_n} - \frac{t_{H_n}(\delta)}{r(\rho)} \xrightarrow{P} 0, \qquad \frac{R_\delta(h)}{R_\delta(0)} \xrightarrow{P} \frac{r(\rho_h)}{r(\rho_0)}. \tag{15}$$
*Hence within this general heterogeneous pairwise-independent class, for common bath entropy $h \in (0, \ln d)$ (or average entropy $\bar{h} := \lim \frac{1}{N_n}\sum_k h_{n,k}$), the linear scaling law $R_\delta(h)/R_\delta(0) \xrightarrow{P} 1 - h/\ln d$ holds **if and only if***
$$r(\rho_h) = \left(1 - \frac{h}{\ln d}\right) r(\rho_0). \tag{16}$$

**Proof.**
Fix $\rho \in \{\rho_0, \rho_h\}$ and $x > 0$, with $m = \lfloor x H_n\rfloor$.

*Step 1: Decoherence control.* By pairwise independence across $s\neq t$ and independence across sites, for any fragment $F$ of size $m$ and any $s \neq t$, $\mathbb{E}[|\gamma_{E\setminus F}(s,t)|] = \prod_{k\notin F} \kappa_{n,k}$. By Lemma 3.1 and Hölder's inequality (convexity of $u \mapsto u^4$),
$$\prod_{k\notin F}\kappa_{n,k} \le \exp\!\left(-\sum_{k\notin F}(1-\kappa_{n,k})\right) \le \exp\!\left(-\frac{N_n - m}{2(\ln d + 2)^4}\left(\frac{1}{N_n - m}\sum_{k\notin F}\chi_{n,k}\right)^4\right).$$
Since $0 \le \chi_{n,k} \le \ln d$ and $m = O(H_n) = o(N_n)$, we have $\frac{1}{N_n - m}\sum_{k\notin F}\chi_{n,k} \to r(\rho) > 0$ uniformly over all fragments $F$ of size $m$. Thus for large $n$, $\mathbb{E}[|\gamma_{E\setminus F}(s,t)|] \le \exp(-c_0 N_n)$ with $c_0 := \frac{r(\rho)^4}{4(\ln d + 2)^4} > 0$. By Theorem 2 (under (6); or trivially $\mathcal{D} \equiv 0$ when $\rho_{S_n}(0)$ is diagonal), $\mathcal{D}(S:F_m;\rho)/H_n \xrightarrow{L^1} 0$.

*Step 2: Regularized-reference typicality bounds on $\chi(S:F;\rho)$.* Condition on a fragment $F$ of size $m$, and fix an arbitrary regularization parameter $\varepsilon \in (0, 1/2)$. For each $k \in F$, put $\sigma_k := \sigma_{n,k}(\rho)$ and define the full-rank regularized state
$$\tilde{\sigma}_k := (1-\varepsilon)\sigma_k + \varepsilon \pi, \qquad \tilde{\sigma} := \bigotimes_{k\in F}\tilde{\sigma}_k, \qquad \sigma := \bigotimes_{k\in F}\sigma_k.$$
Every eigenvalue of $\tilde{\sigma}_k$ lies in $[\varepsilon/d, 1]$, so $0 \le -\ln \tilde{\sigma}_k \le B_\varepsilon := \ln(d/\varepsilon)$ uniformly over all $k$ and $n$. Furthermore, $\tilde{\sigma}_k \ge (1-\varepsilon)\sigma_k$ implies by operator monotonicity of $\ln$ that $0 \le D(\sigma_k \| \tilde{\sigma}_k) \le \ln\frac{1}{1-\varepsilon}$. Put $C_F := \sum_{k\in F}\chi_{n,k}$ and $\tilde{C}_F := \mathbb{E}[D(\tau_{F,s}\|\tilde{\sigma})] = \sum_{k\in F}[\operatorname{Tr}(\sigma_k(-\ln\tilde{\sigma}_k)) - h_{n,k}] = C_F + \sum_{k\in F} D(\sigma_k\|\tilde{\sigma}_k)$, so
$$C_F \le \tilde{C}_F \le C_F + m\ln\frac{1}{1-\varepsilon}. \tag{17}$$
For each fixed $s$, $D(\tau_{F,s}\|\tilde{\sigma}) = \sum_{k\in F} D(\tau_{k,s}\|\tilde{\sigma}_k)$ is a sum of $m$ independent random variables in $[0, B_\varepsilon]$ of mean $\tilde{C}_F$, so $\operatorname{Var}(D(\tau_{F,s}\|\tilde{\sigma})) \le m B_\varepsilon^2$ and hence $\mathbb{E}[\tilde{\Delta}] \le B_\varepsilon\sqrt{m}$. By Lemma 3.2 and $1$-Lipschitz continuity of $L_{H_n}$,
$$\chi(S:F;\rho) \le L_{H_n}(\tilde{C}_F) + \tilde{\Delta} + e^{-1} \le L_{H_n}(C_F) + m\ln\frac{1}{1-\varepsilon} + \tilde{\Delta} + e^{-1}. \tag{18}$$

For the lower bound, observe that $\tilde{\sigma}_k$ and $\sigma_k$ **commute** and share an orthonormal eigenbasis $\{|v_{k,j}\rangle\}_{j=0}^{d-1}$ with eigenvalues $\mu_{k,j}$ (for $\sigma_k$) and $\tilde{\mu}_{k,j} = (1-\varepsilon)\mu_{k,j} + \varepsilon/d$ (for $\tilde{\sigma}_k$). Set $w := m^{2/3}$ and $\tilde{S}_F := \operatorname{Tr}(\sigma(-\ln\tilde{\sigma})) = \sum_{k\in F}\sum_j \mu_{k,j}(-\ln\tilde{\mu}_{k,j}) = S(\sigma) + D(\sigma\|\tilde{\sigma}) \ge S(\sigma)$. Define the spectral projector $P$ of $\sigma$ (and $\tilde{\sigma}$) onto product eigenvectors $|v_{\mathbf{j}}\rangle$ satisfying $\sum_{k\in F}(-\ln\tilde{\mu}_{k,j_k}) \ge \tilde{S}_F - w$. Under the product eigenvalue law $\bigotimes_{k\in F}\{\mu_{k,j}\}$ of $\sigma$, the summands $-\ln\tilde{\mu}_{k,J_k}$ are independent and bounded in $[0, B_\varepsilon]$ with mean $\tilde{S}_F$ and total variance $\le m B_\varepsilon^2$, so Chebyshev's inequality gives
$$\mathbb{E}\big[\operatorname{Tr}(\tau_{F,s}(I-P))\big] = \operatorname{Tr}\big(\sigma(I-P)\big) \le \frac{m B_\varepsilon^2}{w^2}.$$
Moreover, because $\mu_{k,j} \le (1-\varepsilon)^{-1}\tilde{\mu}_{k,j}$, on the range of $P$ every eigenvalue of $\sigma$ satisfies $\prod_{k\in F}\mu_{k,j_k} \le (1-\varepsilon)^{-m} e^{-\tilde{S}_F + w} \le (1-\varepsilon)^{-m} e^{-S(\sigma)+w}$, hence
$$P\sigma P \le \exp\!\left(-S(\sigma) + m\ln\frac{1}{1-\varepsilon} + w\right) P. \tag{19}$$
Next, let $Q_s$ be the spectral projector of $\tau_{F,s}$ onto positive eigenvalues $\nu > 0$ with $-\ln\nu \le \sum_{k\in F} h_{n,k} + w$. Then $\operatorname{rank}(Q_s) \le \exp(\sum_{k\in F} h_{n,k} + w)$. For any distribution $(\lambda_0,\dots,\lambda_{d-1})$ on $d$ outcomes, $\max_{u\in(0,1]} u(\ln u)^2 = 4/e^2$ (attained at $u = e^{-2}$) implies the **universal surprisal variance bound**
$$\operatorname{Var}(-\ln\lambda) \le \sum_{\lambda_i > 0}\lambda_i(\ln\lambda_i)^2 \le \frac{4d}{e^2}, \tag{20}$$
uniformly independent of the spectrum of $\rho_{n,k}$. Thus Chebyshev gives $\operatorname{Tr}(\tau_{F,s}(I - Q_s)) \le \frac{4 d m}{e^2 w^2}$.

Set $A_s := P Q_s P$ ($0 \le A_s \le I$). Writing $\tau - P\tau P = (I-P)\tau + P\tau(I-P)$ and applying Schatten Cauchy–Schwarz gives $\|\tau_{F,s} - P\tau_{F,s}P\|_1 \le 2\sqrt{\operatorname{Tr}(\tau_{F,s}(I-P))}$, so $1 - \operatorname{Tr}(A_s\tau_{F,s}) = \operatorname{Tr}((I-Q_s)\tau_{F,s}) + \operatorname{Tr}(Q_s(\tau_{F,s} - P\tau_{F,s}P)) \le \operatorname{Tr}((I-Q_s)\tau_{F,s}) + 2\sqrt{\operatorname{Tr}(\tau_{F,s}(I-P))}$. Averaging via Jensen yields
$$\mathbb{E}[e] \le \frac{4dm}{e^2 w^2} + \frac{2 B_\varepsilon \sqrt{m}}{w} = O_\varepsilon(m^{-1/6}) \longrightarrow 0.$$
For every distinct pair $s \neq t$, pairwise independence across labels and independence across sites give $\mathbb{E}[\tau_{F,t} \mid \tau_{F,s}] = \sigma$, so by (19),
$$\mathbb{E}\big[\operatorname{Tr}(A_s \tau_{F,t})\big] = \mathbb{E}\big[\operatorname{Tr}(Q_s P\sigma P)\big] \le \operatorname{rank}(Q_s)\|P\sigma P\|_\infty \le \exp\!\left(-C_F + m\ln\frac{1}{1-\varepsilon} + 2w\right).$$
Applying Lemma 3.2 with $C := \big(C_F - m\ln\frac{1}{1-\varepsilon}\big)_+$ gives $e^C \mathbb{E}[b] \le e^{2w}$ and $\mathbb{E}[\ln(1 + e^C b)] \le \ln(1 + e^{2w}) \le 2w + \ln 2$. Since $L_{H_n}(C) \ge L_{H_n}(C_F) - m\ln\frac{1}{1-\varepsilon}$, dividing (12) and (18) by $H_n$ yields
$$\left|\frac{\chi(S:F;\rho)}{H_n} - g_{H_n}\!\left(\frac{C_F}{H_n}\right)\right| \le x\ln\frac{1}{1-\varepsilon} + o_{P,\varepsilon}(1).$$
Sampling $F_m$ uniformly without replacement from $\{1,\dots,N_n\}$, the boundedness $0 \le \chi_{n,k} \le \ln d$ gives $\mathbb{E}[C_{F_m}/m] = \frac{1}{N_n}\sum_{k=1}^{N_n}\chi_{n,k} \to r(\rho)$ and $\operatorname{Var}(C_{F_m}/m) \le (\ln d)^2/m \to 0$, so $C_{F_m}/H_n \xrightarrow{P} x\, r(\rho)$. Since $g_{H_n}$ is $1$-Lipschitz and $\varepsilon \in (0, 1/2)$ is arbitrary, letting $\varepsilon \to 0^+$ and combining with Step 1 proves (14).

*Step 3: Crossing the fixed threshold $1 - \delta$.* By (6) (or the weaker hypothesis for diagonal $\rho_{S_n}(0)$), there exists $T_* < \infty$ such that $g_{H_n}(T_*) \ge 1 - \delta/2$ for all sufficiently large $n$ (or $\ge 1 - (\delta + \alpha)/2 > 1 - \delta$ when $\lim_M\limsup(1-g_{H_n}(M)) = \alpha < \delta$). Since $g_{H_n}$ is non-decreasing, concave, $1$-Lipschitz with $g_{H_n}(0) = 0$, the unique crossing $t_{H_n}(\delta)$ satisfies $1-\delta \le t_{H_n}(\delta) \le T_*$. For any small $\eta \in (0, \min(1-\delta, (\delta-\alpha)/4))$, $t_{H_n}(\delta) + \eta < T_*$, and concavity with endpoint $T_*$ gives uniform secant gaps $g_{H_n}(t_{H_n}(\delta) - \eta) \le 1 - \delta - \frac{\eta(\delta-\alpha)}{2 T_*}$ and $g_{H_n}(t_{H_n}(\delta) + \eta) \ge 1 - \delta + \frac{\eta(\delta-\alpha)}{2 T_*}$. Along any subsequence, pass to a further subsequence where $t_{H_n}(\delta) \to t_* \in [1-\delta, T_*]$ and bracket $m_\delta(\rho)/H_n$ between $(t_* \pm \eta)/r(\rho)$ using (14) and monotonicity of $I(S:F_m;\rho)$ in $m$. This proves (15) jointly for both inputs by a union bound, and hence (16). The mean-threshold version follows identically since $0 \le I(S:F_m;\rho)/H_n \le 2$. $\square$

### Proposition 3.3 (Fixed-Array Deterministic Criterion)

*For any fixed deterministic array $\{U_{k,s}\}$, if at every fixed $x > 0$ typical fragments $F_{\lfloor x H_n\rfloor}$ admit full-rank references $\tilde{\sigma}$ and effects $0 \le A_s \le I$ with $C/H_n \xrightarrow{P} x r(\rho)$, $\Delta/H_n \xrightarrow{P} 0$, $e \xrightarrow{P} 0$, $\ln(1 + e^C b)/H_n \xrightarrow{P} 0$, and $\mathcal{D}(S:F;\rho)/H_n \xrightarrow{P} 0$, then (14)–(16) hold identically for typical fragments of that deterministic array.*

**Proof.** Immediate from Lemma 3.2 and Step 3 of Theorem 4. $\square$

---

## 4. Complete Spectral, Channel, and Dimensional Classification

Within the general heterogeneous pairwise-independent class of Theorem 4, each site $k$ induces a unital mixed-unitary channel $\mathcal{E}_{n,k}(X) := \int_{\mathrm{U}(d)} U X U^\dagger\,d\nu_{n,k}(U)$ with basis-projector images $M_{n,k,i} := \mathcal{E}_{n,k}(|e_i\rangle\langle e_i|)$, satisfying $\sum_{i=0}^{d-1} M_{n,k,i} = I$. For a common diagonal mixed state $\rho_h = \sum_{i=0}^{d-1} \lambda_i |e_i\rangle\langle e_i|$ of entropy $h \in (0, \ln d)$, we have $\sigma_{n,k}(\rho_h) = \sum_{i=0}^{d-1}\lambda_i M_{n,k,i}$.

### Lemma 4.1 (Self-Contained Proof of Scalar Mrs. Gerber's Lemma)

*Fix $q \in (0, 1/2)$. Define $f_q : [0, \ln 2] \to [h_2(q), \ln 2]$ by $f_q(x) := h_2(h_2^{-1}(x) * q)$, where $h_2^{-1} : [0,\ln 2] \to [0, 1/2]$ is the inverse binary entropy and $u * q := u(1-q) + (1-u)q$. Then $f_q$ is strictly convex on $[0, \ln 2]$. Consequently, for every $u \in [0, 1/2]$,*
$$h_2(u * q) - h_2(q) \le \left(1 - \frac{h_2(q)}{\ln 2}\right) h_2(u), \tag{21}$$
*with equality if and only if $u \in \{0, 1/2\}$.*

**Proof.**
Set $u = h_2^{-1}(x) \in (0, 1/2)$ and $v = u * q = q + (1-2q)u \in (q, 1/2)$. Since $x'(u) = \ln\frac{1-u}{u} > 0$ and $v'(u) = 1 - 2q > 0$, the chain rule gives
$$f_q'(x) = (1-2q)\frac{\ln\frac{1-v}{v}}{\ln\frac{1-u}{u}} = c\frac{\operatorname{artanh}(ct)}{\operatorname{artanh}(t)}, \qquad c := 1 - 2q \in (0,1),\quad t := 1 - 2u \in (0, 1).$$
Expanding $\operatorname{artanh}(z) = \sum_{n=0}^\infty \frac{z^{2n+1}}{2n+1}$ yields
$$\frac{\operatorname{artanh}(ct)}{\operatorname{artanh}(t)} = \frac{\sum_{n=0}^\infty c^{2n+1} \frac{t^{2n}}{2n+1}}{\sum_{n=0}^\infty \frac{t^{2n}}{2n+1}} = \mathbb{E}_t\big[c^{2N+1}\big],$$
where $N \in \mathbb{Z}_{\ge 0}$ has weights $w_n(t) \propto \frac{t^{2n}}{2n+1}$. For $0 < t_1 < t_2 < 1$, the ratio $w_n(t_2)/w_n(t_1) \propto (t_2/t_1)^{2n}$ is strictly increasing in $n$ (strict monotone likelihood ratio), whereas $n \mapsto c^{2n+1}$ is strictly decreasing. Thus $\mathbb{E}_t[c^{2N+1}]$ is strictly decreasing in $t \in (0, 1)$, hence $f_q'(x)$ is strictly increasing in $u \in (0, 1/2)$ (and in $x \in (0, \ln 2)$). Therefore $f_q$ is strictly convex on $[0, \ln 2]$, and the secant comparison on $[0, \ln 2]$ yields (21) with strict inequality on $(0, \ln 2)$. $\square$

### Theorem 5 (Complete Spectral, Dimensional, and Physical-Model Classification in the Rate Class)

*Assume the hypotheses of Theorem 4 with identical diagonal mixed inputs $\rho_{n,k} = \rho_h = \operatorname{diag}(\lambda_0,\dots,\lambda_{d-1})$ of entropy $h \in (0, \ln d)$.*

1. *(Dimension $d = 2$ — Complete Universal Dichotomy)* For **arbitrary** heterogeneous site laws $\{\nu_{n,k}\}$ (not assumed pure-balanced), every site satisfies
   $$\chi_{n,k}(\rho_h) \le \left(1 - \frac{h}{\ln 2}\right)\chi_{n,k}(\rho_0), \tag{22}$$
   with equality iff $M_{n,k,0} = \pi$ or $M_{n,k,0}$ is pure. Consequently, $R_\delta(h)/R_\delta(0) \xrightarrow{P} r(\rho_h)/r(\rho_0) \le 1 - h/\ln 2$, with equality **if and only if** $\frac{1}{N_n}\sum_{k=1}^{N_n} \min\big(S(M_{n,k,0}),\, \ln 2 - S(M_{n,k,0})\big) \to 0$ (i.e., a fraction $1 - o(1)$ of sites are either pure-balanced or pure-invariant). In particular, even for a single-type qubit bath at fixed $\delta$, a non-balanced law with $S(M_0) = (1-\delta)\ln 2 \in (0, \ln 2)$ satisfies the fixed-$\delta$ pure calibration for a uniform pointer prior yet **strictly violates** $1 - h/\ln 2$.

2. *(General $d \ge 2$ under Pure-Site Balance)* Suppose a fraction $1 - o(1)$ of sites satisfy $M_{n,k,0} = \pi$ (automatic under Calibration I by Theorem 3(A1), or by hypothesis in the balanced single-type class where $\nu_{n,k} = \nu$ and $M_0 = \pi$). Then:
   - *(Fixed spectrum $\rho_h$)* $R_\delta(h)/R_\delta(0) \xrightarrow{P} 1 - h/\ln d$ holds **if and only if**
     $$\frac{1}{N_n}\sum_{k=1}^{N_n} D\!\left(\sum_{i=0}^{d-1}\lambda_i M_{n,k,i}\,\Bigg\|\,\pi\right) \longrightarrow 0$$
     (for a single type: $\sum_{i=0}^{d-1}\lambda_i M_i = \pi$, in which case $r(\rho_h) > 0$ holds automatically).
   - *(Isotropic-tail spectra)* Whenever $\lambda_1 = \dots = \lambda_{d-1} = \frac{1-\lambda_0}{d-1}$ (i.e., $\rho_h = (1-\eta)|e_0\rangle\langle e_0| + \eta\pi$), pure balance $M_{n,k,0} = \pi$ **automatically suffices** in every dimension $d \ge 2$.
   - *(Universal validity over all diagonal spectra)* In the pure-balanced single-type class ($M_0 = \pi$), the scaling law $R_\delta(h)/R_\delta(0) \xrightarrow{P} 1 - h/\ln d$ holds for **every** diagonal $\rho_h$ (equivalently, for every basis permutation of any fixed nonuniform spectrum $\lambda$) **if and only if** $M_i = \pi$ for all $i = 0, \dots, d-1$ (i.e., $\mathcal{E}\circ\Delta$ is completely depolarizing, which holds automatically for any unitary 1-design / irreducible unitary group representation by Schur's Lemma).

3. *(Random Diagonal-Phase Unitaries and MUB Equivalence)* Suppose $U_{k,s} = \sum_{a=0}^{d-1} e^{i\theta_{k,s,a}} |\phi_a\rangle\langle\phi_a|$ has randomized relative phases ($\mathbb{E}[e^{i(\theta_a - \theta_b)}] = \delta_{ab}$, e.g. i.i.d. uniform in $[0,2\pi)$ or $\{0,\pi\}$) in an interaction eigenbasis $\{|\phi_a\rangle\}$ with unitary overlap matrix $W_{ai} := \langle\phi_a|e_i\rangle$ and bistochastic matrix $B_{ai} := |W_{ai}|^2$. Then $\mathcal{E}(X) = \sum_a |\phi_a\rangle\langle\phi_a| X |\phi_a\rangle\langle\phi_a|$ and $M_i = \sum_a B_{ai}|\phi_a\rangle\langle\phi_a|$, so:
   - Pure balance $M_0 = \pi \iff |W_{a0}|^2 = 1/d$ for all $a$ ($|e_0\rangle$ unbiased with $\{|\phi_a\rangle\}$).
   - Fixed-spectrum mixed scaling (under $M_0 = \pi$) $\iff (B\lambda)_a = 1/d$ for all $a$.
   - **Universal mixed scaling for all diagonal spectra** $\iff |W_{ai}|^2 = 1/d$ for all $a, i$, i.e., **$W$ is a complex Hadamard matrix ($\{|e_i\rangle\}$ and $\{|\phi_a\rangle\}$ are mutually unbiased bases)**.

4. *(Shift-Type Unitaries and Subspace-Spreading Super-Linearity)* Let $U_{k,s} = X_d^{a_{k,s}}$ where $X_d|e_j\rangle = |e_{j+1\bmod d}\rangle$ and $a_{k,s} \sim q$ on $\mathbb{Z}_d$. Then $r(\rho_0) = H(q)$ and $r(\rho_h) = H(q * \lambda) - H(\lambda)$ (circular convolution on $\mathbb{Z}_d$). If $q$ is uniform on $\mathbb{Z}_d$, then $M_i = \pi$ for all $i$ and $1 - h/\ln d$ holds universally. If $q$ is non-uniform and $d \ge 3$, $r(\rho_h)/r(\rho_0)$ can **strictly exceed** $1 - h/\ln d$: e.g., on $\mathbb{Z}_3$ with $q = \lambda = (1/2, 1/2, 0)$, $q * \lambda = (1/4, 1/2, 1/4)$, giving $r(\rho_h)/r(\rho_0) = \frac{1}{2} = 0.500000 > 1 - \frac{\ln 2}{\ln 3} \approx 0.369070$ (satisfying Calibration II at $\delta = 1 - \ln 2/\ln 3$ with a uniform pointer prior).

**Proof.**
*(1)* For $d = 2$, $M_{n,k,1} = I - M_{n,k,0}$. Let the eigenvalues of $M_{n,k,0}$ be $(u_k, 1-u_k)$ with $u_k \in [0, 1/2]$, and let $\rho_h$ have eigenvalues $(\lambda_0, 1-\lambda_0)$ with $q := \min(\lambda_0, 1-\lambda_0) \in (0, 1/2)$. Then $\mathcal{E}_{n,k}(\rho_h) = \lambda_0 M_{n,k,0} + (1-\lambda_0)(I - M_{n,k,0})$ has eigenvalues $(u_k * q,\, 1 - u_k * q)$, so $\chi_{n,k}(\rho_0) = h_2(u_k)$ and $\chi_{n,k}(\rho_h) = h_2(u_k * q) - h_2(q)$. Lemma 4.1 immediately gives (22) with equality iff $u_k \in \{0, 1/2\}$. Averaging over $k$ proves $r(\rho_h) \le (1-h/\ln 2)r(\rho_0)$, with equality iff $\frac{1}{N_n}\sum_k [(1-h/\ln 2)h_2(u_k) - (h_2(u_k*q)-h_2(q))] \to 0$; by strict positivity and continuity of the integrand on $(0, \ln 2)$, this is equivalent to $\frac{1}{N_n}\sum_k \min(h_2(u_k), \ln 2 - h_2(u_k)) \to 0$.

*(2)* Under $M_{n,k,0} = \pi$ on a $1-o(1)$ fraction of sites, $r(\rho_0) = \ln d$, and $r(\rho_h) = \ln d - h - \lim_{n\to\infty}\frac{1}{N_n}\sum_k D(\sigma_{n,k}(\rho_h)\|\pi)$, giving the fixed-spectrum equivalence. In the balanced single-type case, positivity $r(\rho_h) > 0$ is automatic: if $S(\mathcal{E}(\rho_h)) = S(\rho_h)$, strict concavity of $S$ forces $U\rho_h U^\dagger = \rho_*$ almost surely for a fixed state $\rho_*$, so every $U|e_0\rangle$ lies in the $\lambda_0$-eigenspace $V_{\lambda_0}$ of $\rho_*$; since $M_0 = \pi$ has full support $\mathbb{C}^d$, $V_{\lambda_0} = \mathbb{C}^d$, contradicting $h < \ln d$. For isotropic-tail spectra, $\sum_{i=1}^{d-1} M_{n,k,i} = I - M_{n,k,0} = \frac{d-1}{d} I$, so $\sigma_{n,k}(\rho_h) = \pi$ automatically. For universal validity over all permutations of a fixed nonuniform spectrum $\lambda$ (assuming $M_0 = \pi$), sufficiency of $M_i = \pi\;\forall i$ is immediate; for necessity, pick two indices $i \neq j$ and assign two distinct eigenvalues $\lambda_a \neq \lambda_b$ to positions $(i,j)$ vs $(j,i)$ while keeping all other positions fixed—subtracting the two balance equations $\sum_\ell \lambda_\ell M_\ell = \pi$ yields $(\lambda_a - \lambda_b)(M_i - M_j) = 0$, forcing $M_i = M_j$ for all $i,j$, and hence $M_i = \frac{1}{d}\sum_\ell M_\ell = \pi$.

*(3)* Direct computation of $\mathbb{E}_\theta[U_\theta |e_i\rangle\langle e_i| U_\theta^\dagger] = \sum_{a,b} \mathbb{E}[e^{i(\theta_a-\theta_b)}] W_{ai} W_{bi}^* |\phi_a\rangle\langle\phi_b| = \sum_a |W_{ai}|^2 |\phi_a\rangle\langle\phi_a|$ reduces all three claims directly to part (2). (For an explicit non-commuting $d=3$ example where $M_0 = \pi$ holds while MUB fails, take the real orthogonal matrix
$$W = \begin{pmatrix} 1/\sqrt{3} & 1/\sqrt{2} & 1/\sqrt{6} \\ 1/\sqrt{3} & -1/\sqrt{2} & 1/\sqrt{6} \\ 1/\sqrt{3} & 0 & -2/\sqrt{6} \end{pmatrix}, \qquad B = \begin{pmatrix} 1/3 & 1/2 & 1/6 \\ 1/3 & 1/2 & 1/6 \\ 1/3 & 0 & 2/3 \end{pmatrix},$$
which yields $B(1/2, 1/4, 1/4)^T = (1/3, 1/3, 1/3)^T$ and ratio $1 - h/\ln 3 \approx 0.053605$, whereas the equal-entropy permutation $\lambda' = (1/4, 1/2, 1/4)$ gives $B\lambda' = (3/8, 3/8, 1/4)^T$ and ratio $\frac{5\ln 2}{4\ln 3} - \frac{3}{4} \approx 0.038662 < 0.053605$.)

*(4)* Direct computation of $\mathcal{E}(\operatorname{diag}(\lambda)) = \operatorname{diag}(q * \lambda)$ and evaluation at $d=3$, $q = \lambda = (1/2, 1/2, 0)$ gives $H(q) = H(\lambda) = \ln 2$, $q * \lambda = (1/4, 1/2, 1/4)$ with $H(q*\lambda) = \frac{3}{2}\ln 2$, hence $r(\rho_h)/r(\rho_0) = \frac{\frac{1}{2}\ln 2}{\ln 2} = \frac{1}{2} > 1 - \frac{\ln 2}{\ln 3}$. $\square$

---

## 5. Sharpness and Complete Taxonomy of Failures Beyond Pairwise Independence and Single-Type Balance

### Theorem 6 (Deterministic Qubit $d_E = 2$ Counterexample via Correlated Pointer Labels)

*Fix an integer $b \ge 2$, set $\gamma := 2^{-b} \in (0, 1/4]$, and $\alpha := 1 - h_2(\gamma)/\ln 2 \in (0, 1)$. For $L \ge 4$, let $L_U := \lfloor \alpha L \rfloor$, $L_V := L - L_U$, and let $S_L$ have $D_L = 2^L$ pointer states indexed by $s = (u, v) \in \mathbb{F}_2^{L_U} \times \mathbb{F}_2^{L_V}$ with uniform prior ($H_L = L \ln 2$, satisfying $L^1$-AEP). Define the explicit deterministic qubit environment ($d_E = 2$) of $N_L = (2^{L_U} - 1)\cdot 2 \cdot 2^{b(L_V + 1)}$ sites indexed by $k = (a_k, d_k, w_{k,1..b}, c_{k,1..b}) \in (\mathbb{F}_2^{L_U}\setminus\{0\}) \times \mathbb{F}_2 \times (\mathbb{F}_2^{L_V})^b \times \mathbb{F}_2^b$, with*
$$r_k(u) := a_k \cdot u + d_k \in \mathbb{F}_2, \qquad e_k(v) := \prod_{j=1}^b \mathbf{1}\big(w_{k,j}\cdot v + c_{k,j} = 0\big) \in \mathbb{F}_2, \qquad U_{k,(u,v)} := X^{r_k(u) \oplus e_k(v)}. \tag{23}$$
*Then:*

1. *(Exact single-site balance and exact zero discord)* For **every** site $k$, $\bar{\tau}_k(\rho_0) = \bar{\tau}_k(\rho_h) = I/2$ and $M_{k,0} = M_{k,1} = I/2$ identically. For every distinct pair $s \neq t$, at least $2\gamma(1-\gamma) N_L$ sites have $U_{k,s} \rho_h U_{k,t}^\dagger$ traceless, so for every fragment $F_m$ of size $m < 2\gamma(1-\gamma) N_L$ and **every** initial system state $\rho_{S_L}(0)$ (arbitrary coherence), $\mathcal{D}(S:F_m;\rho) \equiv 0$ identically.
2. *(Exact pure-bath capacity saturation)* For every $x \ge 0$, $\frac{I(S:F_{\lfloor x L\rfloor};\rho_0)}{H_L} \xrightarrow{P} \min(x, 1)$, so $m_\delta(0)/((1-\delta)H_L/\ln 2) \xrightarrow{P} 1$ for every $\delta \in (0, 1)$ and Calibration I holds exactly.
3. *(Exact two-slope mixed-bath profile and $\delta$-phase transition)* For every diagonal qubit bath $\rho_h = \operatorname{diag}(1-q, q)$ with $q \in (0, 1/2)$ ($h = h_2(q) \in (0, \ln 2)$) and every $x \ge 0$,
   $$\frac{I(S:F_{\lfloor x L\rfloor};\rho_h)}{H_L} \xrightarrow{P} f_q(x) := \min\!\big(\alpha,\; x\, c_U(q)\big) + \min\!\big(1-\alpha,\; x\, c_V(q)\big), \tag{24}$$
   where $c_U(q) := 1 - \frac{h_2(\gamma*q)}{\ln 2}$, $c_V(q) := \frac{h_2(\gamma*q) - h_2(q)}{\ln 2}$, $c_U(q) + c_V(q) = 1 - \frac{h}{\ln 2}$, and by Lemma 4.1,
   $$x_U(q) := \frac{\alpha}{c_U(q)} \;<\; \frac{1}{1 - h/\ln 2} \;<\; \frac{1-\alpha}{c_V(q)} =: x_V(q). \tag{25}$$
   Setting $\delta_*(q) := 1 - \alpha \frac{\ln 2 - h_2(q)}{\ln 2 - h_2(\gamma*q)} \in (0, 1-\alpha)$:
   - For $\delta \ge \delta_*(q)$: $R_\delta(h)/R_\delta(0) \xrightarrow{P} 1 - h/\ln 2$.
   - For $0 < \delta < \delta_*(q)$: $R_\delta(h)/R_\delta(0) \xrightarrow{P} \frac{(1-\delta)\, c_V(q)}{1 - \alpha - \delta} < 1 - \frac{h}{\ln 2}$.
   - In the small-$\delta$ limit:
     $$\lim_{\delta \to 0^+}\lim_{L\to\infty} \frac{R_\delta(h)}{R_\delta(0)} = \frac{1}{x_V(q)} = \frac{h_2(\gamma*q) - h_2(q)}{h_2(\gamma)} \;<\; 1 - \frac{h}{\ln 2}. \tag{26}$$
   Moreover, as $b \to \infty$ ($\gamma = 2^{-b} \to 0^+$), $\frac{h_2(\gamma*q)-h_2(q)}{h_2(\gamma)} \sim \frac{(1-2q)\ln((1-q)/q)}{b \ln 2} \to 0$, so even in dimension $d_E = 2$ with every site exactly balanced and exact pure capacity saturation, the limiting redundancy ratio can be **arbitrarily close to zero**.
4. *(Variant for literal fixed-$\delta$ Calibration II)* Adding two pointer states $0_+, 0_-$ each of probability $\delta/2$ (with the remaining $2^L$ states $(u,v)$ having probability $(1-\delta)/2^L$) and doubling $N_L$ by an independent bit $g_k \in \{0,1\}$ with $c_k(0_+) = g_k, c_k(0_-) = 1 - g_k$ preserves exact single-site balance $\bar{\tau}_k = I/2$ on every site and exact zero discord, achieves literal fixed-$\delta$ pure calibration $R_\delta(0) \sim N_L \ln 2 / H_L$, and still yields $R_\delta(h)/R_\delta(0) \xrightarrow{P} \frac{(1-\delta)c_V(q)}{1-\alpha-\delta} < 1 - h/\ln 2$ whenever $\delta < \delta_*(q)$.

**Proof.**
*(1)* For every $k$, since $a_k \neq 0$, as $u$ ranges uniformly over $\mathbb{F}_2^{L_U}$ for any fixed $v$, $a_k \cdot u + d_k$ takes $0$ and $1$ equally often, so $c_k(U, V) \sim \mathrm{Bern}(1/2)$ and $\bar{\tau}_k(\rho_0) = \bar{\tau}_k(\rho_h) = I/2$, $M_{k,0} = M_{k,1} = I/2$. For any distinct $(u, v) \neq (u', v')$:
- If $u = u'$ and $v \neq v'$: since the two augmented vectors $(v, 1), (v', 1) \in \mathbb{F}_2^{L_V+1}$ are linearly independent over $\mathbb{F}_2$, the $2b$ bits $(w_{k,j}\cdot v + c_{k,j},\, w_{k,j}\cdot v' + c_{k,j})_{j=1..b}$ are exact i.i.d. uniform over $\mathcal{K}_L$. Thus $e_k(v), e_k(v')$ are exact independent $\mathrm{Bern}(\gamma)$ random variables over $k \sim \mathrm{Unif}(\mathcal{K}_L)$, giving $\mathbb{P}_k(c_k(u,v) \neq c_k(u,v')) = \mathbb{P}_k(e_k(v) \neq e_k(v')) = 2\gamma(1-\gamma)$.
- If $u \neq u'$: letting $p_u := \mathbb{P}(a_k\cdot(u-u')=1) = \frac{2^{L_U-1}}{2^{L_U}-1} > \frac{1}{2}$ and $\beta := \mathbb{P}_k(e_k(v)\neq e_k(v')) \in \{0, 2\gamma(1-\gamma)\} \subset [0, 3/8]$, independence of $(a_k, d_k)$ from $(w_k, c_k)$ gives $\mathbb{P}_k(c_k(u,v) \neq c_k(u',v')) = \beta + p_u(1-2\beta) > \frac{1}{2} > 2\gamma(1-\gamma)$.
Whenever $c_k(s) \neq c_k(t)$, $\operatorname{Tr}(U_{k,s}\rho_h U_{k,t}^\dagger) = \operatorname{Tr}(X\rho_h) = 0$ for every diagonal $\rho_h$. Hence for $m < 2\gamma(1-\gamma) N_L$, every pair $s \neq t$ has at least one witness site outside $F_m$, giving $\gamma_{E\setminus F_m}(s,t) = 0$ and $\mathcal{D}(S:F_m;\rho) \equiv 0$.

*(2)–(3)* Since all conditional states commute in the computational basis, $\chi(S:F_m;\rho_q) = I(U, V : Y_{F_m}^{(q)})$, where $Y_k^{(q)} = r_k(U) \oplus e_k(V) \oplus Z_k$ with $Z_k \sim \mathrm{Bern}(q)$ i.i.d. Sampling $m = \lfloor x L\rfloor$ sites without replacement from $\mathcal{K}_L$ has total variation distance at most $\frac{m(m-1)}{2 N_L} = O(L^2 2^{-L}) \to 0$ from $m$ i.i.d. draws $K_1, \dots, K_m \sim \mathrm{Unif}(\mathcal{K}_L)$; furthermore, replacing $a_{K_i} \sim \mathrm{Unif}(\mathbb{F}_2^{L_U}\setminus\{0\})$ by $a_{K_i} \sim \mathrm{Unif}(\mathbb{F}_2^{L_U})$ shifts the joint law of $K_1,\dots,K_m$ by at most $m 2^{-L_U} = O(L 2^{-\alpha L}) \to 0$ in total variation distance. Thus we work with $m$ i.i.d. sites where $R_i(u) = a_{K_i}\cdot u + d_{K_i}$ is exact pairwise-independent $\mathrm{Bern}(1/2)$ across $u$, and $E_i(v) = e_{K_i}(v)$ is exact pairwise-independent $\mathrm{Bern}(\gamma)$ across $v$, mutually independent across $(i, R, E)$.

By the chain rule, $I(U, V : Y^m) = I(U : Y^m) + I(V : Y^m \mid U)$. Given $U$ and the frozen fragment, XORing out $R^m(U)$ yields $I(V : Y^m \mid U) = I(V : E^m(V) \oplus Z^m)$. Because $E_i(v)$ has exact marginals $\mathrm{Bern}(\gamma)$ and exact pairwise independence across $v \neq v'$, Theorem 4 applied directly to system $V$ (entropy $L_V \ln 2 \sim (1-\alpha)L\ln 2$, single-site rate $h_2(\gamma*q) - h_2(q)$) yields for **every** $q \in [0, 1/2)$ and $x > 0$:
$$\frac{I(V : Y^m \mid U)}{L\ln 2} \xrightarrow{P} \min\!\big(1-\alpha,\; x\, c_V(q)\big). \tag{27}$$
For $I(U : Y^m)$, first note the elementary upper bound: $I(U : Y^m) \le L_U\ln 2 \sim \alpha L\ln 2$, and for $x < x_V(q)$, subtracting (27) from $I(U,V:Y^m) \le m(\ln 2 - h_2(q))$ yields $\frac{I(U:Y^m)}{L\ln 2} \le x(1 - h_2(q)/\ln 2 - c_V(q)) + o_P(1) = x c_U(q) + o_P(1)$, hence $\frac{I(U:Y^m)}{L\ln 2} \le \min(\alpha, x c_U(q)) + o_P(1)$ for all $x > 0$.

For the matching lower bound on $I(U : Y^m)$, fix any $x \in (0, x_V(q))$. Let $P_V(y) := 2^{-L_V}\sum_{v} P_{\mathrm{BSC}(q)}(y \mid E^m(v))$ and $Q(y) := \prod_{i=1}^m \mathrm{Bern}(\gamma*q)(y_i)$, so $P_{Y^m|U=u}(y) = P_V(y \oplus R^m(u))$. Choose $\eta > 0$ small enough that $L_V \ln 2 - m(h_2(\gamma*q) - h_2(q) + 2\eta) \ge \eta L$ for large $L$ (possible since $x < x_V(q)$). Define the jointly typical indicator
$$J(e, y) := \mathbf{1}\Big\{P_{\mathrm{BSC}(q)}(y\mid e) \le e^{-m(h_2(q)-\eta)},\;\; Q(y) \ge e^{-m(h_2(\gamma*q)+\eta)}\Big\}$$
(valid also at $q=0$ since $P_{\mathrm{BSC}(0)}(y|e) = \mathbf{1}_{y=e} \le 1 < e^{m\eta}$). Put $P_V^{\mathrm{typ}}(y) := 2^{-L_V}\sum_v P_{\mathrm{BSC}(q)}(y|E^m(v)) J(E^m(v), y)$ and $Q^{\mathrm{typ}}(y) := \mathbb{E}[P_V^{\mathrm{typ}}(y)]$. By Chebyshev on i.i.d. surprisals, $\mathbb{E}[\|P_V - P_V^{\mathrm{typ}}\|_1] = \|Q - Q^{\mathrm{typ}}\|_1 = \mathbb{P}(J(E^m, Y^m) = 0) = O(1/m) \to 0$. Using **only pairwise independence** of $E^m(v)$ across $v \neq v'$, for every $y \in \mathcal{Y}_{\mathrm{typ}} := \{y : Q(y) \ge e^{-m(h_2(\gamma*q)+\eta)}\}$ (which satisfies $|\mathcal{Y}_{\mathrm{typ}}| \le e^{m(h_2(\gamma*q)+\eta)}$),
$$\operatorname{Var}\big(P_V^{\mathrm{typ}}(y)\big) \le 2^{-L_V} \mathbb{E}\big[P_{\mathrm{BSC}(q)}(y\mid E^m)^2 J(E^m, y)\big] \le 2^{-L_V} e^{-m(h_2(q)-\eta)} Q(y).$$
By Cauchy–Schwarz over $\mathcal{Y}_{\mathrm{typ}}$ and $\sum_{y\in\mathcal{Y}_{\mathrm{typ}}} Q(y) \le 1$,
$$\mathbb{E}\big[\|P_V^{\mathrm{typ}} - Q^{\mathrm{typ}}\|_1\big] \le \sqrt{|\mathcal{Y}_{\mathrm{typ}}|\sum_{y\in\mathcal{Y}_{\mathrm{typ}}}\operatorname{Var}(P_V^{\mathrm{typ}}(y))} \le \sqrt{e^{m(h_2(\gamma*q)+\eta)} 2^{-L_V} e^{-m(h_2(q)-\eta)}} \le e^{-\eta L / 2} \longrightarrow 0.$$
Thus $\epsilon_V := \frac{1}{2}\|P_V - Q\|_1 \xrightarrow{P} 0$. Consequently, the joint law of $(U, Y^m)$ is within TV distance $\epsilon_V$ of $(U, \tilde{Y}^m)$, where $\tilde{Y}^m = R^m(U) \oplus \tilde{Z}^m$ with $\tilde{Z}^m \sim \mathrm{Bern}(\gamma*q)^{\otimes m}$. By Audenaert continuity of $H(Y^m)$ and $H(Y^m|U)$ on alphabet size $2^m$, $\frac{1}{L}|I(U:Y^m) - I(U:\tilde{Y}^m)| \le \frac{2}{L}(\epsilon_V m\ln 2 + h_2(\epsilon_V)) \xrightarrow{P} 0$. Applying Theorem 4 to the pairwise-independent channel $U \mapsto R^m(U) \oplus \tilde{Z}^m$ (rate $\ln 2 - h_2(\gamma*q)$) gives $\frac{I(U:\tilde{Y}^m)}{L\ln 2} \xrightarrow{P} \min(\alpha, x c_U(q))$, proving (24) for all $x < x_V(q)$. For $x \ge x_V(q)$: when $q = 0$, $x_U(0) = x_V(0) = 1$ and monotonicity in $x$ gives $\frac{I(U,V:Y^m)}{L\ln 2} \to 1$; when $q \in (0, 1/2)$, $x_U(q) < x_V(q)$ by Lemma 4.1, so monotonicity of $I(U:Y^m)$ gives $\frac{I(U:Y^m)}{L\ln 2} \to \alpha$ for all $x \ge x_V(q)$ as well. Combining with (27) establishes (24) for all $x \ge 0$. Inverting the strictly increasing piecewise-linear function $f_q(x) = 1-\delta$ yields the exact phase transition at $\delta_*(q)$ and (26).

*(4)* Let $Z_0 := \mathbf{1}_{S \in \{0_+, 0_-\}}$ ($\mathbb{P}(Z_0 = 1) = \delta$). Then $H_L = h_2(\delta) + \delta\ln 2 + (1-\delta)L\ln 2 \sim (1-\delta)L\ln 2$, and $I(S:F_m;\rho_q) = I(Z_0:F_m) + \delta I(S:F_m|Z_0=1) + (1-\delta)I(S:F_m|Z_0=0) = O(1) + (1-\delta) f_q(m/L) L\ln 2 + o_P(L)$, so $I(S:F_{\lfloor x L\rfloor};\rho_q)/H_L \xrightarrow{P} f_q(x)$. For $q = 0$, $f_0(x) = \min(x, 1)$ crosses $1-\delta$ at $x = 1-\delta$, giving $m_\delta(0) \sim (1-\delta)L \sim H_L/\ln 2$ (Calibration II), while for $q \in (0, 1/2)$ and $\delta < \delta_*(q)$, $f_q(x)$ crosses $1-\delta$ at $x = (1-\delta-\alpha)/c_V(q)$, giving $R_\delta(h)/R_\delta(0) \xrightarrow{P} \frac{(1-\delta)c_V(q)}{1-\alpha-\delta} < 1 - h/\ln 2$. $\square$

---

### Theorem 7 (Mixedness-Enhanced Redundancy, Redundancy Collapse, and Cross-Type Cancellation in $d_E \ge 3$ under Calibration II)

*Fix $d \ge 3$ and $\delta \in (0, 1)$, and consider the pairwise-independent rate class (Theorem 4) with a uniform pointer prior ($H_n = \ln D_n \to \infty$, $t_{H_n}(\delta) = 1 - \delta$).*

1. *(Mixedness-enhanced Quantum Darwinism: $R_\delta(h) > R_\delta(0)$)* Let a fraction $\alpha_1 = 1 - \delta$ of sites draw Haar-random unitaries from $\mathrm{U}(d)$ and a fraction $\alpha_2 = \delta$ draw block-diagonal unitaries $1 \oplus V$ with $V \sim \mathrm{Haar}(\mathrm{U}(d-1))$ (leaving $|e_0\rangle$ invariant). Then:
   - Pure calibration holds literally: $r(\rho_0) = (1-\delta)\ln d$, so $m_\delta(0) \sim \frac{(1-\delta)H_n}{(1-\delta)\ln d} = H_n/\ln d$ and $R_\delta(0) \sim N_n \ln d / H_n$.
   - For any diagonal $\rho_h = \operatorname{diag}(\lambda_0,\dots,\lambda_{d-1})$, $\sigma_2(\rho_h) = \operatorname{diag}(\lambda_0, \bar{\lambda}_\perp, \dots, \bar{\lambda}_\perp)$ with $\bar{\lambda}_\perp := \frac{1-\lambda_0}{d-1}$, giving
     $$\frac{R_\delta(h)}{R_\delta(0)} \xrightarrow{P} \left(1 - \frac{h}{\ln d}\right) + \frac{\delta}{1-\delta}\frac{S(\sigma_2(\rho_h)) - h}{\ln d}, \tag{28}$$
     which is **strictly greater** than $1 - h/\ln d$ whenever $(\lambda_1,\dots,\lambda_{d-1})$ is non-uniform.
   - For $\rho_h = \operatorname{diag}(0, 1-\epsilon, \epsilon, 0, \dots, 0)$ with $h = h_2(\epsilon) \in (0, \delta\ln(d-1))$, $S(\sigma_2(\rho_h)) = \ln(d-1)$, and (28) exceeds $1$:
     $$\frac{R_\delta(h)}{R_\delta(0)} \xrightarrow{P} 1 + \frac{\delta\ln(d-1) - h}{(1-\delta)\ln d} \;>\; 1,$$
     showing that mixing the environment can **strictly increase** redundancy above the pure bath while remaining below the universal fixed-$\delta$ ceiling $\frac{1}{1-\delta}(1 - h/\ln d)$ of Theorem 3(B1).

2. *(Complete redundancy collapse)* When $\delta \ge 1 - \frac{\ln(d-1)}{\ln d}$, taking a fraction $\alpha_1 = \frac{(1-\delta)\ln d}{\ln(d-1)} \le 1$ of sites drawing $V \oplus 1$ ($V \sim \mathrm{Haar}(\mathrm{U}(d-1))$ on $\operatorname{span}\{|e_0\rangle,\dots,|e_{d-2}\rangle\}$) and $1-\alpha_1$ identity sites gives $R_\delta(0) \sim N_n\ln d / H_n$, yet for $\rho_h = \operatorname{diag}(\frac{1}{d-1},\dots,\frac{1}{d-1}, 0)$ (entropy $h = \ln(d-1) < \ln d$), every $U_{k,s}$ commutes with $\rho_h$, giving $\chi(S:F_m;\rho_h) \equiv 0$ and **$R_\delta(h) = 0$ identically**.

3. *(Cross-type cancellation)* In $d = 3$ with $\rho_h = \operatorname{diag}(1/4, 1/2, 1/4)$, combining Type 1 (the non-MUB diagonal-phase law $W$ of Theorem 5(3), having $r_{1,0} = \ln 3$ and $\sigma_1(\rho_h) = \operatorname{diag}(3/8,3/8,1/4) \neq \pi$) with Type 2 (dark-waking $1 \oplus \mathrm{U}(2)$, having $r_{2,0} = 0$ and $\sigma_2(\rho_h) = \operatorname{diag}(1/4, 3/8, 3/8) \neq \pi$) at weights $\alpha_1 = \frac{S(3/8,3/8,1/4) - h}{\ln 3 - h} \approx 0.72124$, $\alpha_2 = 1 - \alpha_1 = \delta \approx 0.27876$ satisfies Calibration II and $R_\delta(h)/R_\delta(0) \xrightarrow{P} 1 - h/\ln 3$ **exactly**, even though **neither** site type satisfies $\sigma_j(\rho_h) = \pi$.

**Proof.**
All three claims are immediate consequences of Theorem 4 by evaluating $\sigma_j(\rho_0)$ and $\sigma_j(\rho_h)$ explicitly: in (1), $r(\rho_0) = (1-\delta)\ln d$ and $r(\rho_h) = (1-\delta)(\ln d - h) + \delta(S(\sigma_2(\rho_h)) - h)$, with $S(\sigma_2(\rho_h)) > h$ strictly by strict concavity of $S$ whenever $(\lambda_1,\dots,\lambda_{d-1})$ is non-uniform; in (2), $r(\rho_0) = \alpha_1\ln(d-1) = (1-\delta)\ln d$ while $U\rho_h U^\dagger = \rho_h$ for all $U$, so $I(S:F_m;\rho_h) = \mathcal{D}(S:F_m;\rho_h) = 0$ for diagonal $\rho_S(0)$ (and $\chi \equiv 0$ always); in (3), $r_{1,h} = r_{2,h} = S(3/8,3/8,1/4) - h > 0$, so $r(\rho_h) = r_{2,h} = \alpha_1(\ln 3 - h) = (1 - h/\ln 3) r(\rho_0)$ while $m_\delta(0) \sim \frac{(1-\delta)H_n}{\alpha_1\ln 3} = \frac{H_n}{\ln 3}$ (since $\alpha_1 = 1 - \delta$). $\square$

---

### Proposition 8 (Infinite-Dimensional and Heavy-Tailed Pointer Distributions)

1. *(Infinite-dimensional pointer satisfying $L^1$-AEP and Theorem 4)* Let $p_k = (1-r)r^k$ on $\mathcal{S} = \mathbb{Z}_{\ge 0}$ ($D = \infty$) with $r = 1 - \varepsilon \to 1^-$. Then $H = -\ln\varepsilon + \frac{r}{\varepsilon}(-\ln r) = \ln(1/\varepsilon) + 1 + O(\varepsilon)$, and setting $K := \lceil r/\varepsilon\rceil$,
   $$1 - g_H(1) = \frac{1}{H}\sum_{k \ge K} (1-r)r^k (-\ln r)\left(k - \frac{r}{\varepsilon}\right) = \frac{K r^K (-\ln r)}{H} = \frac{e^{-1} + O(\varepsilon)}{\ln(1/\varepsilon) + 1} \longrightarrow 0.$$
   Hence $X_H \xrightarrow{L^1} 1$ ($L^1$-AEP holds, so (6) holds despite $\ln D = \infty$), and Theorems 2–5 apply directly.

2. *(Super-exponential heavy tail breaking pure calibration even for an ideal Haar bath)* Let $p_0 = 1 - \alpha_H$ and $p_1 = \dots = p_{D_H} = \alpha_H/D_H$ with $\alpha_H := 1/\ln H \to 0$ and $D_H := \lceil \exp(H/\alpha_H)\rceil$. Then $H(S) = h_2(\alpha_H) + \alpha_H \ln D_H \sim H$, yet for every fixed $t > 0$,
   $$g_{H(S)}(t) = \frac{(1-\alpha_H)\ln\frac{1}{1-\alpha_H} + \alpha_H \min(\ln(D_H/\alpha_H),\, t H(S))}{H(S)} = \alpha_H t + o(1) \longrightarrow 0.$$
   By Theorem 1(2) (universal clipped bound), for **every** interaction (including an ideal Haar-random pure bath!), $I(S:F_m;\rho_0)/H(S) \le g_{H(S)}(m\ln d / H(S)) + o(1) \to 0$ for every $m = O(H(S))$. Hence $m_\delta(0)/H(S) \to \infty$ and $R_\delta(0)/(N\ln d / H(S)) \to 0$.

**Proof.**
Direct computation using $\sum_{k\ge K}(1-r)r^k k = r^K(K + r/(1-r))$ for (1), and Theorem 1(2) for (2). $\square$

---

## 6. Complete Decision Summary for `PC-14211`

| Setting | Pure-bath calibration | Universal range of $R_\delta(h)/R_\delta(0)$ | Exact necessary & sufficient condition for $R_\delta(h)/R_\delta(0) \to 1 - h/\ln d$ |
| :--- | :--- | :--- | :--- |
| **Arbitrary deterministic array** (model-free, Thm. 3A) | Calibration I (small-$\delta$ / capacity-saturating $\iff L^1$-AEP + pure fragment isotropy) | $[0,\; 1 - h/\ln d]$ | **Both** $\bar{D}_1(\rho_h) \to 0$ (1-site isotropy) **and** $\frac{1}{m}\mathcal{I}_{\mathrm{tot}}(\bar{\tau}_{F_m}(\rho_h)) \xrightarrow{P} 0$ $\forall x < \frac{1}{\ln d - h}$ |
| **Arbitrary deterministic array** (model-free, Thm. 3B) | Calibration II (fixed $\delta \in (0,1)$, $m_\delta(0) \sim H/\ln d$) | $[0,\; \frac{1}{1-\delta}(1 - h/\ln d)]$ | Two-sided relative-entropy deficit matching Eq. (9) at $m_h(1\pm\varepsilon)$ |
| **Heterogeneous / continuous-type pairwise-indep. class** (Thm. 4) | Calibration I or II (with UI surprisal, allowing $D=\infty$) | $[0,\; \frac{1}{1-\delta}(1 - h/\ln d)]$ ($[0, 1-h/\ln 2]$ if $d=2$) | $r(\rho_h) = (1 - h/\ln d)\, r(\rho_0)$ |
| **Qubits ($d=2$), pairwise-indep. class** (Thm. 5.1) | Calibration I or II (arbitrary site laws) | $[0,\; 1 - h/\ln 2]$ | Fraction $1-o(1)$ of sites have $\mathcal{E}_{n,k}(\rho_0) \in \{I/2\} \cup \{\text{pure}\}$ |
| **Qubits ($d=2$), correlated labels** (Thm. 6) | Calibration I **and** Calibration II (every site balanced $I/2$) | Spans $(0,\; 1 - h/\ln 2]$ | Fails strictly for $\delta < \delta_*(q)$ whenever Condition (M2) breaks |
| **Single-type pure-balanced ($M_0 = I/d$, $d\ge 2$)** (Thm. 5.2) | Calibration I or II | $(0,\; 1 - h/\ln d]$ | Fixed $\rho_h$: $\sum_i \lambda_i M_i = I/d$; all diagonal $\rho_h$: $M_i = I/d$ $\forall i$ |
| **Random diagonal phases** (Thm. 5.3) | $M_0 = I/d \iff |W_{a0}|^2 = 1/d$ | $(0,\; 1 - h/\ln d]$ | Fixed $\rho_h$: $B\lambda = (1/d,\dots,1/d)^T$; all diagonal $\rho_h$: **$W$ complex Hadamard (MUB)** |
| **Multi-type $d \ge 3$ with dark subspaces** (Thm. 7) | Calibration II (fixed $\delta$) | Can **exceed $1$** ($R_\delta(h) > R_\delta(0)$!) or collapse to $0$ | Cross-type rate balance $r(\rho_h) = (1-h/\ln d) r(\rho_0)$ |

---

## 7. References

1. W. H. Zurek, *Quantum Theory of the Classical: Einselection, Envariance, Quantum Darwinism and Extantons*, Entropy 24, 1520 (2022), `https://arxiv.org/abs/2208.09019` (§4.2.2–4.2.3, Eqs. (4.32)–(4.33d)).
2. M. Zwolak, H. T. Quan, and W. H. Zurek, *Quantum Darwinism in a Mixed Environment*, Phys. Rev. Lett. 103, 110402 (2009), `https://arxiv.org/abs/0904.0418`.
3. M. Zwolak, H. T. Quan, and W. H. Zurek, *Quantum Darwinism in non-ideal environments*, Phys. Rev. A 81, 062110 (2010), `https://arxiv.org/abs/0911.4307` (§§II–V).
4. R. Blume-Kohout and W. H. Zurek, *Quantum Darwinism: Entanglement, branches, and the emergent classicality of redundantly stored quantum information*, Phys. Rev. A 73, 062310 (2006), `https://arxiv.org/abs/quant-ph/0505031`.
5. K. M. R. Audenaert, *A sharp continuity estimate for the von Neumann entropy*, J. Phys. A: Math. Theor. 40, 8127 (2007), `https://arxiv.org/abs/quant-ph/0610146`.
6. A. Winter, *Tight uniform continuity bounds for quantum entropies: conditional entropy, relative entropy distance and energy constraints*, Commun. Math. Phys. 347, 291–313 (2016), `https://arxiv.org/abs/1507.07775`.
7. A. D. Wyner and J. Ziv, *A theorem on the entropy of certain binary sequences and applications: Part I*, IEEE Trans. Inf. Theory 19(6), 769–772 (1973).
8. Prior Physics Commons submission `#7045` (*A fixed-deficit criterion for the mixed-bath redundancy law and an equal-entropy counterexample in dimension three*), `https://github.com/OpenRSI-Foundation/physics-commons/issues/7045`.
