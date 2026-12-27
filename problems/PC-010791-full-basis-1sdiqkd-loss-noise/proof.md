# Loss and Noise Tolerance of Full-Basis One-Sided Device-Independent Quantum Key Distribution

**Problem:** `PC-010791` (`PC-10791`)
**Author:** Qingyun Qian (`https://github.com/QingyunQian`, The Hong Kong University of Science and Technology (Guangzhou))

---

## Executive Summary and Main Resolution

We consider entanglement-based one-sided device-independent quantum key distribution (1sDI-QKD) in prime-power dimensions $d = p^r \ge 2$ under the honest depolarizing-loss model of Mothsara *et al.* (`arXiv:2607.08709`) and Bluhm *et al.* (`arXiv:2608.25915`):

- **Trust model:** Bob's measurement device is fully calibrated on $\mathcal{H}_B = \mathbb{C}^d$ and performs projective measurements in either $m = 2$ or all $m = d + 1$ finite-field stabilizer mutually unbiased bases (MUBs) $\{N_{b|y} = |\psi_b^y\rangle\langle\psi_b^y|\}_{b=0}^{d-1}$, satisfying $|\langle\psi_b^y|\psi_{b'}^{y'}\rangle|^2 = 1/d$ for $y \neq y'$. Alice's measurement device (arbitrary Hilbert space $\mathcal{H}_A$, arbitrary POVMs $\{M_{a|x}\}_{a \in \{0,\dots,d-1,\perp\}}$), the bipartite source, and the channel are completely untrusted.
- **Honest data model:** The distributed pair is the $d$-dimensional isotropic state with visibility $\nu \in [0, 1]$ (equivalently depolarizing probability $q = 1 - \nu$ in `arXiv:2608.25915`),
  $$\rho_{\mathrm{iso}}(\nu) = \nu |\Phi_d^+\rangle\langle\Phi_d^+| + (1 - \nu)\frac{\mathbb{I}_{d^2}}{d^2}, \qquad |\Phi_d^+\rangle = \frac{1}{\sqrt{d}}\sum_{j=0}^{d-1}|j\rangle_A|j\rangle_B,$$
  passed through an erasure channel on Alice's side with detection efficiency $\eta \in [0, 1]$. Alice's no-click events are recorded as an additional outcome $\perp$ (no adversarial post-selection), so the honest distributed state and honest steering assemblage on Bob's system are
  $$\rho_{AB}^{\mathrm{hon}}(\nu, \eta) = \eta\,\rho_{\mathrm{iso}}(\nu) + (1 - \eta)|\perp\rangle\langle\perp|_A \otimes \frac{\mathbb{I}_d}{d},$$
  $$\sigma_{a|x}^{\mathrm{hon}}(\nu, \eta) = \begin{cases} \dfrac{\eta}{d}\!\left(\nu N_{a|x} + (1 - \nu)\dfrac{\mathbb{I}_d}{d}\right), & a \in \{0, \dots, d-1\}, \\[8pt] (1 - \eta)\dfrac{\mathbb{I}_d}{d}, & a = \perp. \end{cases}$$
- **Reconciliation and key rate:** Bob supplies the raw key for one-way reverse reconciliation on matching measurement settings ($x = y$), with reconciliation leakage
  $$\mathrm{leak}_{\mathrm{IR}}^{\leftarrow}(\nu, \eta) = H(B_y|A_y) = (1 - \eta)\log_2 d + \eta\,h_d(\nu),$$
  where
  $$h_d(\nu) := -\!\left(\nu + \frac{1 - \nu}{d}\right)\log_2\!\left(\nu + \frac{1 - \nu}{d}\right) - (d - 1)\frac{1 - \nu}{d}\log_2\!\left(\frac{1 - \nu}{d}\right).$$
  Following Eq. (6), (11), and (13) of `arXiv:2607.08709`, we evaluate the asymptotic Devetak–Winter secret key rate per sifted matching round against collective attacks (and coherent attacks via the Generalized Entropy Accumulation Theorem of `arXiv:2608.25915`) for three protocols:
  - **Protocol Ia (Two-basis):** $m = 2$ MUBs ($x, y \in \{0, 1\}$), raw key from basis $y = 0$ (or both matching bases), rate $r_\infty^{\mathrm{2\text{-}basis}}(\nu, \eta)$.
  - **Protocol Ib (Full-basis, single designated key basis / spot-checking):** All $m = d + 1$ MUBs used for parameter estimation (constraining the full correlation table $p(a,b|x,y)$), raw key from a single designated basis $y = 0$:
    $$r_\infty^{\mathrm{single}}(\nu, \eta) = \max\!\left\{0,\; \inf_{\mathcal{F}_{d+1}(\nu,\eta)} H(B_0|E) - \mathrm{leak}_{\mathrm{IR}}^{\leftarrow}(\nu, \eta)\right\}.$$
  - **Protocol Ic (Full-basis, all matching bases):** All $m = d + 1$ MUBs used uniformly for both parameter estimation and raw key generation:
    $$r_\infty^{\mathrm{all}}(\nu, \eta) = \max\!\left\{0,\; \inf_{\mathcal{F}_{d+1}(\nu,\eta)} \frac{1}{d + 1}\sum_{y=0}^d H(B_y|E) - \mathrm{leak}_{\mathrm{IR}}^{\leftarrow}(\nu, \eta)\right\}.$$
    *(Remark on sifting factor: Including the uniform basis-matching sifting probability $1/(d+1)$ per raw round multiplies $r_\infty^{\mathrm{all}}$ by the positive constant $1/(d+1)$ and leaves the positive-key region $\mathcal{R}_{\mathrm{all}}(d)$ identical.)*

### Complete Answer to `PC-010791`

Our four main theorems establish a **sharp, universal dichotomy** valid for **every prime power $d = p^r \ge 2$**:

1. **Two-basis protocol (Theorem 1 — exact closed form):**
   $$r_\infty^{\mathrm{2\text{-}basis}}(\nu, \eta) = \max\!\Big\{0,\; (2\eta - 1)\log_2 d - 2\eta\,h_d(\nu)\Big\}, \qquad \mathcal{R}_{\mathrm{2\text{-}basis}}(d) = \left\{(\nu, \eta) \in (0, 1]^2 : \eta > \frac{\log_2 d}{2\big(\log_2 d - h_d(\nu)\big)}\right\}.$$
2. **Full-basis single-designated-key-basis variant (Theorem 2 — exact collapse; answer: NO):**
   Even when the complete $(d+1)$-MUB correlation table $p(a,b|x,y)$ (which tomographically fixes the entire steering assemblage $\{\sigma_{a|x}^{\mathrm{hon}}(\nu,\eta)\}_{x=0}^d$) is enforced, using a single designated key basis yields **zero advantage** over the two-basis protocol:
   $$r_\infty^{\mathrm{single}}(\nu, \eta) = r_\infty^{\mathrm{2\text{-}basis}}(\nu, \eta), \qquad \mathcal{R}_{\mathrm{single}}(d) = \mathcal{R}_{\mathrm{2\text{-}basis}}(d) \qquad \forall d = p^r \ge 2,\ \forall (\nu, \eta) \in [0, 1]^2.$$
   In particular, this explains why the lossless $d = 3$ single-key-basis von Neumann curve in Appendix B.2, Fig. 5 of `arXiv:2608.25915` cannot exceed the two-basis noise threshold $q_{\mathrm{cr}} = 1 - \nu_{\mathrm{cr}} = 0.23919$.
3. **Universal erasure upper bound and noiseless collapse (Theorem 3):**
   For every prime power $d \ge 2$ and every $(\nu, \eta) \in [0, 1]^2$,
   $$r_\infty^{\mathrm{all}}(\nu, \eta) \le r_{\mathrm{hon}}(\nu, \eta) := \max\!\Big\{0,\; (2\eta - 1)\log_2 d - \eta\,H_{\mathrm{iso}}(\nu)\Big\},$$
   where $H_{\mathrm{iso}}(\nu) = S(\rho_{\mathrm{iso}}(\nu))$. Consequently:
   - **$r_\infty^{\mathrm{all}}(\nu, \eta) = 0$ for all $\eta \le 1/2$ and all $\nu \in [0, 1]$**, disproving the conjecture in Section IV.A.1 of `arXiv:2607.08709` that Protocol Ic could certify positive key below $\eta = 1/2$ under one-way reverse reconciliation without post-selection.
   - **At $\nu = 1$ (noiseless)**, all three protocols coincide identically: $r_\infty^{\mathrm{all}}(1, \eta) = r_\infty^{\mathrm{single}}(1, \eta) = r_\infty^{\mathrm{2\text{-}basis}}(1, \eta) = \max\{0, (2\eta - 1)\log_2 d\}$.
4. **Full-basis all-matching-bases variant (Theorem 4 & Corollary 5 — strict separation; answer: YES for simultaneous noise and loss):**
   Using the Brown–Fawzi–Fawzi (BFF) integral representation inside the joint Level-1 NPA-MP relaxation and an exact Clifford + symplectic-permutation symmetry reduction, we obtain an exact closed-form elementary integral lower bound $H_{\mathrm{L1\text{-}BFF}}(d, \nu, \eta)$ (and a completely parameter-free closed-form bound $H_{\mathrm{elem}}(d, \nu, \eta)$) proving rigorously for **every prime power $d = p^r \ge 2$**:
   $$\mathcal{R}_{\mathrm{2\text{-}basis}}(d) = \mathcal{R}_{\mathrm{single}}(d) \;\subsetneq\; \mathcal{R}_{\mathrm{all}}(d) \;\subseteq\; \mathcal{R}_{\mathrm{hon}}(d).$$
   Specifically, for **every prime power $d \ge 2$**, there is a substantial open region of simultaneous noise and loss $(\nu, \eta) \in (0, 1)^2$ in which both the two-basis protocol and the single-key full-basis protocol yield **strictly zero** asymptotic key while the all-matching-bases full-MUB protocol certifies **strictly positive** asymptotic secret key. As $d$ grows, our certified lower bound approaches $100\%$ of the device-dependent upper bound $r_{\mathrm{hon}}$ ($86.2\%$ at $d=2$, $93.8\%$ at $d=3$, $96.2\%$ at $d=4$, $97.4\%$ at $d=5$, $98.5\%$ at $d=7$, $99.2\%$ at $d=11$, and $100\% - O(1/d)$ as $d \to \infty$), bracketing the true critical thresholds to within $< 0.005$ at $d = 3$ and $< 0.0005$ at $d = 11$.

---

## 1. Preliminaries: Finite-Field Stabilizer MUBs and Conditional Entropy Duality

### 1.1 Finite-Field Heisenberg–Weyl Group and Complete MUBs

Let $d = p^r \ge 2$ be a prime power and $\mathbb{F}_d$ the finite field of order $d$. Fix the canonical nontrivial additive character $\chi : \mathbb{F}_d \to \mathrm{U}(1)$, $\chi(z) = \exp\!\big(\frac{2\pi i}{p}\operatorname{Tr}_{\mathbb{F}_d/\mathbb{F}_p}(z)\big)$, and label the computational basis of $\mathcal{H}_B = \mathbb{C}^d$ by $\{|j\rangle : j \in \mathbb{F}_d\}$. Define the phase and shift unitaries
$$Z(u)|j\rangle = \chi(u j)|j\rangle, \qquad X(v)|j\rangle = |j + v\rangle \qquad (u, v \in \mathbb{F}_d),$$
which obey the Weyl commutation relation $X(v)Z(u) = \chi(-uv) Z(u)X(v)$. For any pair $\mathbf{u} = (u, v) \in \mathbb{F}_d^2$, the projective Heisenberg–Weyl operator $W_{\mathbf{u}} = \alpha(\mathbf{u}) Z(u)X(v)$ (with phase $\alpha(u, v) = \chi(-2^{-1} uv)$ for odd $p$, and $\alpha(u, v) = i^{\operatorname{Tr}_{\mathbb{F}_d/\mathbb{F}_2}(uv)}$ for $p = 2$, adjusted by signs $\pm 1$ on each isotropic line so that every line closes with phase $+1$) satisfies:
1. $W_{\mathbf{0}} = \mathbb{I}_d$, $W_{\mathbf{u}}^\dagger = W_{-\mathbf{u}}$, and $\operatorname{Tr}(W_{\mathbf{u}}^\dagger W_{\mathbf{v}}) = d\,\delta_{\mathbf{u},\mathbf{v}}$.
2. $W_{\mathbf{u}} W_{\mathbf{v}} = \omega(\mathbf{u},\mathbf{v}) W_{\mathbf{u}+\mathbf{v}}$ with $|\omega(\mathbf{u},\mathbf{v})| = 1$ and commutation factor $\omega(\mathbf{u},\mathbf{v})\omega(\mathbf{v},\mathbf{u})^{-1} = \chi(\langle\mathbf{u},\mathbf{v}\rangle)$, where $\langle(u_1,v_1),(u_2,v_2)\rangle = u_1 v_2 - v_1 u_2$ is the non-degenerate alternating $\mathbb{F}_d$-bilinear symplectic form on $\mathbb{F}_d^2$.
3. **MUB partition (Desarguesian spread):** $\mathbb{F}_d^2 \setminus \{\mathbf{0}\}$ partitions into $d + 1$ lines $\ell_0, \ell_1, \dots, \ell_d$ of size $d - 1$:
   $$\ell_0 = \{(u, 0) : u \in \mathbb{F}_d^\times\}, \qquad \ell_x = \{(s_x v, v) : v \in \mathbb{F}_d^\times\} \quad (s_x \in \mathbb{F}_d,\ x = 1, \dots, d).$$
   For each line $\ell_x$, the abelian subgroup $\{W_{\mathbf{u}} : \mathbf{u} \in \ell_x \cup \{\mathbf{0}\}\}$ has a unique joint orthonormal eigenbasis $\{|\psi_a^x\rangle\}_{a \in \mathbb{F}_d}$ (with $x = 0$ the computational basis), forming the standard Wootters–Fields / Klappenecker–Rötteler complete set of $d + 1$ MUBs with $|\langle\psi_a^x|\psi_b^y\rangle|^2 = 1/d$ for $x \neq y$, and
   $$W_{\mathbf{u}} = \sum_{a \in \mathbb{F}_d} \chi(\kappa_x(\mathbf{u})\,a)\,N_{a|x} \qquad (\mathbf{u} \in \ell_x),$$
   where $N_{a|x} = |\psi_a^x\rangle\langle\psi_a^x|$ and $\kappa_x : \ell_x \xrightarrow{\sim} \mathbb{F}_d^\times$ is $\mathbb{F}_d$-linear (specifically $\kappa_0(u,0) = u$ and $\kappa_x(s_x v, v) = v$ up to basis relabeling).
4. **Tomographic completeness:** The $(d+1)d$ MUB projectors form a tight rank-1 frame on $\mathcal{B}(\mathbb{C}^d)$ with exact inversion
   $$X = \sum_{y=0}^d \sum_{b=0}^{d-1} \operatorname{Tr}(N_{b|y} X)\,N_{b|y} - \operatorname{Tr}(X)\,\mathbb{I}_d \qquad \forall X \in \mathcal{B}(\mathbb{C}^d).$$
   Hence observing the complete $(d+1)$-MUB correlation table $p(a,b|x,y) = \operatorname{Tr}(N_{b|y}\sigma_{a|x})$ uniquely fixes Bob's entire steering assemblage $\{\sigma_{a|x}\}$ on $\mathbb{C}^d$.
5. **Regular $Z$-derangement property:** For every nontrivial $u \in \mathbb{F}_d^\times$ and every complementary MUB $x \in \{1, \dots, d\}$, $Z(u)$ normalizes the stabilizer subgroup $\mathcal{S}_x = \{W_{\mathbf{v}} : \mathbf{v} \in \ell_x \cup \{\mathbf{0}\}\}$ and multiplies $W_{(s_x v, v)}$ by the nontrivial character $\chi(u v)$. Consequently, conjugation by $Z(u)$ acts on $\{N_{a|x}\}_{a \in \mathbb{F}_d}$ as a regular permutation with no fixed points:
   $$Z(u)\,N_{a|x}\,Z(u)^\dagger = N_{a + \pi_x(u)|x} \qquad (\pi_x : \mathbb{F}_d \xrightarrow{\sim} \mathbb{F}_d\text{ bijective},\ \pi_x(0) = 0).$$
6. **Clifford symmetry:** The finite-field Clifford group $G_d = \mathrm{SL}(2, \mathbb{F}_d) \ltimes \mathbb{F}_d^2$ acts projectively by unitaries $\{C_g\}_{g \in G_d} \subset \mathrm{U}(\mathbb{C}^d)$ normalizing $\{W_{\mathbf{u}}\}$ ($C_g W_{\mathbf{u}} C_g^\dagger = \phi_g(\mathbf{u}) W_{g\mathbf{u}}$), permuting the $d+1$ MUBs 2-transitively, and acting transitively on pairs $(\mathbf{u}, \mathbf{v}) \in (\mathbb{F}_d^2 \setminus \{\mathbf{0}\})^2$ of any fixed symplectic inner product $\langle\mathbf{u}, \mathbf{v}\rangle = \delta \in \mathbb{F}_d^\times$.

### 1.2 Exact Relative-Entropy Identity for $H(B_y|E)$

**Lemma 1.** *Let $|\Psi\rangle_{ABE}$ be any pure tripartite state purifying $\rho_{AB} = \operatorname{Tr}_E|\Psi\rangle\langle\Psi|_{ABE}$, and let $\mathcal{Z}_y(\cdot) = \sum_{b=0}^{d-1}(\mathbb{I}_A \otimes N_{b|y})(\cdot)(\mathbb{I}_A \otimes N_{b|y})$ denote Bob's projective dephasing channel in basis $y$. Then*
$$H(B_y|E)_\Psi = S\big(\mathcal{Z}_y(\rho_{AB})\big) - S(\rho_{AB}) = D\big(\rho_{AB} \,\|\, \mathcal{Z}_y(\rho_{AB})\big).$$

*Proof.* For each outcome $b \in \{0, \dots, d-1\}$, the subnormalized vector $|\phi_b^y\rangle_{AE} := (\mathbb{I}_A \otimes \langle\psi_b^y|_B \otimes \mathbb{I}_E)|\Psi\rangle_{ABE}$ is pure on $\mathcal{H}_A \otimes \mathcal{H}_E$, so its reduced states $\sigma_b^E = \operatorname{Tr}_A|\phi_b^y\rangle\langle\phi_b^y|$ and $\sigma_b^A = \operatorname{Tr}_E|\phi_b^y\rangle\langle\phi_b^y| = \operatorname{Tr}_B[(\mathbb{I}_A \otimes N_{b|y})\rho_{AB}]$ have identical nonzero spectra. Writing $p_b = \operatorname{Tr}\sigma_b^E = \operatorname{Tr}\sigma_b^A$ and $\hat{\sigma}_b = \sigma_b / p_b$, we have
$$H(B_y E)_\Psi = H(\{p_b\}) + \sum_b p_b S(\hat{\sigma}_b^E) = H(\{p_b\}) + \sum_b p_b S(\hat{\sigma}_b^A) = S\big(\mathcal{Z}_y(\rho_{AB})\big),$$
while $S(\rho_E) = S(\rho_{AB})$ by purity of $|\Psi\rangle_{ABE}$. Subtracting gives $H(B_y|E)_\Psi = S(\mathcal{Z}_y(\rho_{AB})) - S(\rho_{AB})$. Since $\mathcal{Z}_y$ is a pinching channel, $\operatorname{Tr}[\rho_{AB}\log_2 \mathcal{Z}_y(\rho_{AB})] = \operatorname{Tr}[\mathcal{Z}_y(\rho_{AB})\log_2 \mathcal{Z}_y(\rho_{AB})] = -S(\mathcal{Z}_y(\rho_{AB}))$, yielding $D(\rho_{AB}\|\mathcal{Z}_y(\rho_{AB}))$. $\square$

---

## 2. Theorem 1: Exact Asymptotic Key Rate of the Two-Basis Protocol

**Theorem 1 (Exact Two-Basis Rate).** *For every prime power $d \ge 2$ (using any two stabilizer MUBs, without loss of generality $y = 0$ ($Z$) and $y = 1$ ($X$)) and every $(\nu, \eta) \in [0, 1]^2$, even when the full two-basis steering assemblage $\{\sigma_{a|0}^{\mathrm{hon}}(\nu,\eta), \sigma_{a|1}^{\mathrm{hon}}(\nu,\eta)\}$ is constrained, both the single-key and two-key variants of the two-basis protocol satisfy*
$$\inf_{\mathcal{F}_2(\nu,\eta)} H(B_0|E) = \inf_{\mathcal{F}_2(\nu,\eta)} \frac{H(B_0|E) + H(B_1|E)}{2} = \eta\big(\log_2 d - h_d(\nu)\big),$$
*and therefore*
$$r_\infty^{\mathrm{2\text{-}basis}}(\nu, \eta) = \max\!\Big\{0,\; (2\eta - 1)\log_2 d - 2\eta\,h_d(\nu)\Big\}.$$
*The exact positive-key region is*
$$\mathcal{R}_{\mathrm{2\text{-}basis}}(d) = \left\{(\nu, \eta) \in (0, 1]^2 \;:\; \eta > \frac{\log_2 d}{2\big(\log_2 d - h_d(\nu)\big)}\right\}.$$

*Proof.*
**Lower bound.** By the Berta–Christandl–Colbeck–Renes–Renner entropic uncertainty relation applied to Bob's two MUBs (maximum squared overlap $c = 1/d$) and data processing on Alice's measurement $A_{1-y}$,
$$H(B_y|E) \ge -\log_2 c - H(B_{1-y}|A_{1-y}) = \log_2 d - \big[(1 - \eta)\log_2 d + \eta\,h_d(\nu)\big] = \eta\big(\log_2 d - h_d(\nu)\big)$$
for each $y \in \{0, 1\}$. Subtracting $\mathrm{leak}_{\mathrm{IR}}^{\leftarrow}(\nu, \eta) = (1-\eta)\log_2 d + \eta h_d(\nu)$ yields $r_\infty^{\mathrm{2\text{-}basis}}(\nu,\eta) \ge \max\{0, (2\eta - 1)\log_2 d - 2\eta h_d(\nu)\}$.

**Matching upper bound (explicit 3-component quantum attack).** Let $p(0) = \nu + \frac{1-\nu}{d}$ and $p(w) = \frac{1-\nu}{d}$ for $w \in \mathbb{F}_d^\times$, so $H(\{p(w)\}) = h_d(\nu)$. Define three explicit strategies controlled by a classical flag $F \in \{1, 2, 3\}$ held by Eve (and accessible to Alice's untrusted box):
- **Component $F = 1$ (purified $x=0$ assemblage, click only on $x=0$):** Eve samples $a \in \mathbb{F}_d$ uniformly, sends $a$ to Alice's box (which outputs $a$ if $x=0$ and $\perp$ if $x=1$), prepares a pure purification $|\zeta_a\rangle_{BE'}$ of $\hat{\sigma}_{a|0}^{\mathrm{hon}} = \nu N_{a|0} + (1-\nu)\mathbb{I}_d/d$, sends $B$ to Bob, and keeps $E = (F=1, a, E')$. Since $|\zeta_a\rangle_{BE'}$ is pure on $BE'$, for any basis $y \in \{0, 1\}$ the post-measurement states of $E'$ given $B_y = b$ are pure, so $H(E'|B_y, a) = 0$ and
  $$H(B_y|E', a) = H(B_y)_{\hat{\sigma}_{a|0}^{\mathrm{hon}}} - S(\hat{\sigma}_{a|0}^{\mathrm{hon}}) = \begin{cases} h_d(\nu) - h_d(\nu) = 0, & y = 0, \\ \log_2 d - h_d(\nu), & y = 1. \end{cases}$$
  The resulting assemblage is $\sigma_{a|0}^{(1)} = \frac{1}{d}\hat{\sigma}_{a|0}^{\mathrm{hon}}$, $\sigma_{\perp|0}^{(1)} = 0$, $\sigma_{a|1}^{(1)} = 0$, $\sigma_{\perp|1}^{(1)} = \frac{\mathbb{I}_d}{d}$.
- **Component $F = 2$ (purified $x=1$ assemblage, click only on $x=1$):** Symmetric with $0 \leftrightarrow 1$: $H(B_0|E, F=2) = \log_2 d - h_d(\nu)$, $H(B_1|E, F=2) = 0$, and assemblage $\sigma_{a|0}^{(2)} = 0$, $\sigma_{\perp|0}^{(2)} = \frac{\mathbb{I}_d}{d}$, $\sigma_{a|1}^{(2)} = \frac{1}{d}\hat{\sigma}_{a|1}^{\mathrm{hon}}$, $\sigma_{\perp|1}^{(2)} = 0$.
- **Component $F = 3$:**
  - *If $\eta \ge 1/2$:* Eve prepares the Bell-diagonal state on $\mathbb{C}^d \otimes \mathbb{C}^d$ with product weights,
    $$\rho_{AB}^{\mathrm{BD}} = \sum_{u, v \in \mathbb{F}_d} p(u) p(v)\,(\mathbb{I}_A \otimes X(u) Z(v))|\Phi_d^+\rangle\langle\Phi_d^+|(\mathbb{I}_A \otimes Z(-v)X(-u)),$$
    holds its purification $E'$, and Alice measures honestly ($M_{a|x} = N_{a|x}^T$, click probability $1$). Since $Z(v)$ acts trivially on $N_{a|0}$ and shifts $N_{a|1}$ regularly while $X(u)$ acts trivially on $N_{a|1}$ and shifts $N_{a|0}$ regularly, $\rho_{AB}^{\mathrm{BD}}$ reproduces $\sigma_{a|x}^{\mathrm{hon}}(\nu, 1)$ identically for both $x \in \{0, 1\}$. Moreover, $S(\rho_{AB}^{\mathrm{BD}}) = H(\{p(u)p(v)\}) = 2 h_d(\nu)$ and $S(\mathcal{Z}_y(\rho_{AB}^{\mathrm{BD}})) = \log_2 d + h_d(\nu)$ for $y \in \{0, 1\}$, so by Lemma 1, $H(B_0|E, F=3) = H(B_1|E, F=3) = \log_2 d - h_d(\nu)$. Mixing $(F=1, 2, 3)$ with weights $(1-\eta, 1-\eta, 2\eta - 1)$ reproduces $\{\sigma_{a|x}^{\mathrm{hon}}(\nu, \eta)\}_{x=0,1}$ identically and yields
    $$H(B_y|E) = (1 - \eta)\cdot 0 + (1 - \eta)\big(\log_2 d - h_d(\nu)\big) + (2\eta - 1)\big(\log_2 d - h_d(\nu)\big) = \eta\big(\log_2 d - h_d(\nu)\big) \qquad (y \in \{0, 1\}).$$
  - *If $\eta < 1/2$:* Eve shares the maximally entangled state $|\Phi_d^+\rangle_{BE'}$ with Bob and instructs Alice to output $\perp$ for both $x \in \{0, 1\}$, yielding $\sigma_{\perp|x}^{(3)} = \mathbb{I}_d/d$ and $H(B_0|E, F=3) = H(B_1|E, F=3) = 0$. Mixing $(F=1, 2, 3)$ with weights $(\eta, \eta, 1 - 2\eta)$ reproduces $\{\sigma_{a|x}^{\mathrm{hon}}(\nu, \eta)\}_{x=0,1}$ identically and again gives $H(B_y|E) = \eta(\log_2 d - h_d(\nu))$ for both $y \in \{0, 1\}$.

Upper and lower bounds coincide everywhere on $[0, 1]^2$. $\square$

---

## 3. Theorem 2: Exact Collapse of Single-Key-Basis Full-$(d+1)$-MUB 1sDI-QKD (Protocol Ib)

**Theorem 2 (Exact Collapse of Protocol Ib).** *For every prime power $d = p^r \ge 2$ with the complete set of $d+1$ finite-field stabilizer MUBs and every $(\nu, \eta) \in [0, 1]^2$, even when the full correlation table $p(a, b|x, y)$ across all $(d+1)^2$ setting pairs (and hence the complete steering assemblage $\{\sigma_{a|x}^{\mathrm{hon}}(\nu, \eta)\}_{x=0}^d$) is constrained, designating a single key basis $y = 0$ yields no improvement over the two-basis protocol:*
$$\inf_{\mathcal{F}_{d+1}(\nu,\eta)} H(B_0|E) = \eta\big(\log_2 d - h_d(\nu)\big), \qquad r_\infty^{\mathrm{single}}(\nu, \eta) = r_\infty^{\mathrm{2\text{-}basis}}(\nu, \eta), \qquad \mathcal{R}_{\mathrm{single}}(d) = \mathcal{R}_{\mathrm{2\text{-}basis}}(d).$$

*Proof.*
**Lower bound.** Discarding $d - 1$ bases gives $\inf_{\mathcal{F}_{d+1}} H(B_0|E) \ge \inf_{\mathcal{F}_2} H(B_0|E) = \eta(\log_2 d - h_d(\nu))$ by Theorem 1.

**Matching upper bound (explicit phase-dephasing + noisy key-measurement attack).** Without loss of generality let the designated key basis be $y = 0$ (the computational basis). First construct the lossless ($\eta = 1$) rank-$d$ phase-dephased Bell-diagonal state on $\mathbb{C}^d \otimes \mathbb{C}^d$:
$$\rho_{AB}^{(0)}(\nu) := \sum_{u \in \mathbb{F}_d} p(u)\,(\mathbb{I}_A \otimes Z(u))|\Phi_d^+\rangle\langle\Phi_d^+|(\mathbb{I}_A \otimes Z(-u)),$$
where $p(0) = \nu + \frac{1-\nu}{d}$ and $p(u) = \frac{1-\nu}{d}$ for $u \in \mathbb{F}_d^\times$. Because Alice's measurement device is untrusted, Eve programs Alice's POVMs as follows:
- On the $d$ non-key bases $x \in \{1, \dots, d\}$: sharp honest measurements $M_{a|x} = N_{a|x}^T$.
- On the designated key basis $x = 0$: classically depolarized measurement $M_{a|0} = \nu N_{a|0}^T + (1 - \nu)\frac{\mathbb{I}_d}{d}$ (realizable by a projective Naimark dilation, i.e., measuring $N_{a|0}^T$ and applying a classical $d$-ary symmetric noise channel with visibility $\nu$).

We verify that $(\rho_{AB}^{(0)}(\nu), \{M_{a|x}\}_{x=0}^d)$ reproduces the **complete** honest $(d+1)$-MUB assemblage at $\eta = 1$:
1. *Key basis $x = 0$:* Since $Z(u)|a\rangle = \chi(ua)|a\rangle$ contributes only a global phase on $|a\rangle_B$, we have $\operatorname{Tr}_A[(N_{a|0}^T \otimes \mathbb{I}_B)\rho_{AB}^{(0)}(\nu)] = \frac{1}{d}N_{a|0}$. Applying Alice's noisy POVM $M_{a|0}$ gives
   $$\sigma_{a|0} = \frac{1}{d}\!\left(\nu N_{a|0} + (1 - \nu)\frac{\mathbb{I}_d}{d}\right) = \sigma_{a|0}^{\mathrm{hon}}(\nu, 1).$$
2. *Every complementary basis $x \in \{1, \dots, d\}$:* By the regular $Z$-derangement property (Section 1.1), $Z(u) N_{a|x} Z(-u) = N_{a + \pi_x(u)|x}$ where $\pi_x : \mathbb{F}_d \xrightarrow{\sim} \mathbb{F}_d$ is bijective with $\pi_x(0) = 0$. Therefore,
   $$\sigma_{a|x} = \operatorname{Tr}_A\!\left[(N_{a|x}^T \otimes \mathbb{I}_B)\rho_{AB}^{(0)}(\nu)\right] = \frac{1}{d}\sum_{u \in \mathbb{F}_d} p(u)\,Z(u) N_{a|x} Z(-u) = \frac{1}{d}\!\left(\nu N_{a|x} + (1 - \nu)\frac{\mathbb{I}_d}{d}\right) = \sigma_{a|x}^{\mathrm{hon}}(\nu, 1).$$

Now evaluate Eve's conditional entropy $H(B_y|E)$ for the purification of $\rho_{AB}^{(0)}(\nu)$ using Lemma 1:
- $S(\rho_{AB}^{(0)}(\nu)) = H(\{p(u)\}) = h_d(\nu)$ (since $\{(\mathbb{I}_A \otimes Z(u))|\Phi_d^+\rangle\}_{u \in \mathbb{F}_d}$ is orthonormal).
- Dephasing Bob in basis $y = 0$ destroys all relative phases $\chi(uj)$:
  $$\mathcal{Z}_0\big(\rho_{AB}^{(0)}(\nu)\big) = \frac{1}{d}\sum_{j \in \mathbb{F}_d} |j\rangle\langle j|_A \otimes |j\rangle\langle j|_B \implies S\big(\mathcal{Z}_0(\rho_{AB}^{(0)}(\nu))\big) = \log_2 d.$$
  Hence $H(B_0|E)_{\rho_{AB}^{(0)}} = \log_2 d - h_d(\nu)$.
- *(Remark on non-key bases $y \ge 1$):* By contrast, for every $y \in \{1, \dots, d\}$, $\mathcal{Z}_y((\mathbb{I}_A\otimes Z(u))|\Phi_d^+\rangle\langle\Phi_d^+|(\mathbb{I}_A\otimes Z(-u))) = \frac{1}{d}\sum_a N_{a|y}^T \otimes N_{a+\pi_y(u)|y}$ has mutually orthogonal supports across $u \in \mathbb{F}_d$, so $S(\mathcal{Z}_y(\rho_{AB}^{(0)})) = \log_2 d + h_d(\nu)$ and $H(B_y|E)_{\rho_{AB}^{(0)}} = \log_2 d$. Thus Eve gains maximum knowledge on basis $0$ at the cost of zero knowledge on all $d$ other bases — which is precisely why Protocol Ib collapses while Protocol Ic does not!

Finally, extend to arbitrary detection efficiency $\eta \in [0, 1]$ via a 3-component classical flag $F \in \{1, 2, 3\}$ held by Eve:
- **Component $F = 1$:** Eve prepares $|\psi_b^0\rangle_B$ (known to Eve, $H(B_0|E, F=1) = 0$); Alice clicks on $x = 0$ with classical noise $p(u)$ (yielding $\sigma_{a|0}^{\mathrm{hon}}(\nu, 1)$) and outputs $\perp$ on all $x \in \{1, \dots, d\}$.
- **Component $F = 2$:** Eve prepares $\rho_{AB}^{(0)}(\nu)$ (purified by $E$, $H(B_0|E, F=2) = \log_2 d - h_d(\nu)$); Alice outputs $\perp$ on $x = 0$ and measures honestly $N_{a|x}^T$ on all $x \in \{1, \dots, d\}$.
- **Component $F = 3$:** If $\eta \ge 1/2$, Eve uses the full lossless attack $(\rho_{AB}^{(0)}(\nu), \{M_{a|x}\}_{x=0}^d)$ above ($H(B_0|E, F=3) = \log_2 d - h_d(\nu)$) with mixture weights $(1-\eta, 1-\eta, 2\eta - 1)$. If $\eta < 1/2$, Eve shares $|\Phi_d^+\rangle_{BE'}$ with Bob ($H(B_0|E, F=3) = 0$) and Alice outputs $\perp$ on all $x \in \{0, \dots, d\}$, with mixture weights $(\eta, \eta, 1 - 2\eta)$.

In both regimes, the mixture reproduces the complete $(d+1)$-MUB assemblage $\{\sigma_{a|x}^{\mathrm{hon}}(\nu, \eta)\}_{x=0}^d$ identically and achieves $H(B_0|E) = \eta(\log_2 d - h_d(\nu))$. $\square$

**Consequence for `arXiv:2608.25915` (Fig. 5):** Because Appendix B.2 of `arXiv:2608.25915` evaluates the lossless $d = 3$ four-MUB protocol with a single designated key basis (Section 4: *"For key rounds, both parties perform measurements in a fixed basis"*), Theorem 2 proves that its true asymptotic 1sDI key rate is identically $\max\{0, \log_2 3 - 2 h_3(1 - q)\}$, hitting zero at $q_{\mathrm{cr}} = 0.239192$ ($\nu_{\mathrm{cr}} = 0.760808$). Thus no higher level of the NPA-MP hierarchy can raise the single-key-basis curve above the two-basis protocol; surpassing two bases strictly requires using multiple (all) matching bases for key generation.

---

## 4. Theorem 3: Universal Upper Bound and Noiseless / $\eta \le 1/2$ Collapse

**Theorem 3 (Honest Erasure-Purification Upper Bound).** *For every prime power $d \ge 2$ and every $(\nu, \eta) \in [0, 1]^2$, the all-matching-bases protocol (Protocol Ic) — indeed any one-way reverse-reconciliation protocol keeping $\perp$ as an extra outcome, even if both Alice and Bob are device-dependent — satisfies*
$$r_\infty^{\mathrm{all}}(\nu, \eta) \le r_{\mathrm{hon}}(\nu, \eta) := \max\!\Big\{0,\; (2\eta - 1)\log_2 d - \eta\,H_{\mathrm{iso}}(\nu)\Big\},$$
*where $H_{\mathrm{iso}}(\nu) = -\big(\nu + \frac{1-\nu}{d^2}\big)\log_2\big(\nu + \frac{1-\nu}{d^2}\big) - (d^2 - 1)\frac{1-\nu}{d^2}\log_2\big(\frac{1-\nu}{d^2}\big)$. In particular:*
1. *For all $\eta \le 1/2$ and all $\nu \in [0, 1]$, $r_\infty^{\mathrm{all}}(\nu, \eta) = 0$.*
2. *At $\nu = 1$ (noiseless), all three protocols coincide identically:*
   $$r_\infty^{\mathrm{all}}(1, \eta) = r_\infty^{\mathrm{single}}(1, \eta) = r_\infty^{\mathrm{2\text{-}basis}}(1, \eta) = \max\!\big\{0,\; (2\eta - 1)\log_2 d\big\}, \qquad \eta_{\mathrm{cr}}(\nu = 1) = \frac{1}{2}.$$

*Proof.* The honest state $\rho_{AB}^{\mathrm{hon}}(\nu, \eta) = \eta\,\rho_{\mathrm{iso}}(\nu) \oplus (1-\eta)(|\perp\rangle\langle\perp|_A \otimes \frac{\mathbb{I}_d}{d})$ together with Alice's honest measurements is itself a valid feasible point in $\mathcal{F}_{d+1}(\nu, \eta)$. Because the click subspace $\operatorname{span}\{|0\rangle_A, \dots, |d-1\rangle_A\}$ and the erasure state $|\perp\rangle_A$ are orthogonal on $A$ and preserved by $\mathcal{Z}_y$ (which acts only on $B$), we have
$$S(\rho_{AB}^{\mathrm{hon}}) = h_2(\eta) + \eta H_{\mathrm{iso}}(\nu) + (1 - \eta)\log_2 d,$$
$$S\big(\mathcal{Z}_y(\rho_{AB}^{\mathrm{hon}})\big) = h_2(\eta) + \eta\big(\log_2 d + h_d(\nu)\big) + (1 - \eta)\log_2 d \qquad \forall y \in \{0, \dots, d\}.$$
By Lemma 1, Eve's purification $|\Psi^{\mathrm{hon}}\rangle_{ABE}$ (which sends $|\Phi_d^+\rangle_{BE}$ to Bob and Eve whenever Alice's qudit is erased!) yields
$$H(B_y|E)_{\Psi^{\mathrm{hon}}} = \eta\big(\log_2 d + h_d(\nu) - H_{\mathrm{iso}}(\nu)\big) \qquad \forall y \in \{0, \dots, d\}.$$
Subtracting $\mathrm{leak}_{\mathrm{IR}}^{\leftarrow}(\nu, \eta) = (1 - \eta)\log_2 d + \eta h_d(\nu)$ yields $r_\infty^{\mathrm{all}}(\nu, \eta) \le \max\{0, (2\eta - 1)\log_2 d - \eta H_{\mathrm{iso}}(\nu)\}$. Since $H_{\mathrm{iso}}(\nu) \ge 0$, for all $\eta \le 1/2$ we have $(2\eta - 1)\log_2 d - \eta H_{\mathrm{iso}}(\nu) \le 0$. At $\nu = 1$, $H_{\mathrm{iso}}(1) = h_d(1) = 0$, matching the two-basis lower bound $(2\eta - 1)\log_2 d$. $\square$

*(Remark: Theorem 3 refutes the suggestion in Section IV.A.1 of `arXiv:2607.08709` that Protocol Ic might attain positive key below $\eta = 1/2$. The $1/m$ steering threshold of `Acin2016` applies to post-selected or direct-reconciliation settings; under one-way reverse reconciliation keeping $\perp$ as an extra outcome, the erasure channel is antidegradable for $\eta \le 1/2$.)*

---

## 5. Theorem 4: Exact Closed-Form Certified Lower Bound for Protocol Ic (All Prime Powers $d \ge 2$)

Why does Protocol Ic beat Protocols Ia and Ib whenever $\nu < 1$ and $\eta > 1/2$? Because Eve must commit to a **single** tripartite state $|\Psi\rangle_{ABE}$ and **single** collection of Alice operators $\{M_{a|x}\}_{x=0}^d$ that simultaneously reproduce all $d + 1$ MUBs while minimizing the **average** $\overline{H}(B|E) = \frac{1}{d+1}\sum_{y=0}^d H(B_y|E)_\Psi$. Optimizing each $H(B_y|E)$ separately would recover only $\eta(\log_2 d - h_d(\nu))$ by Theorem 2; coupling all $d + 1$ bases inside a single joint moment matrix unlocks the full-basis advantage.

### 5.1 Joint Level-1 NPA-MP + BFF Formulation

By the Brown–Fawzi–Fawzi (BFF) variational integral representation of conditional von Neumann entropy (`brown2024device`, Theorem 2.5; `arXiv:2608.25915`, Theorem D.1), for any pure state $|\Psi\rangle_{ABE}$,
$$\overline{H}(B|E)_\Psi = \frac{1}{\ln 2}\int_0^1 \frac{dt}{t} \left[1 + \frac{1}{d+1}\sum_{y=0}^d \sum_{b=0}^{d-1} \inf_{Z_{b,y} \in \mathcal{B}(\mathcal{H}_E)} \langle\Psi|\Big(N_{b|y}\otimes\big(Z_{b,y} + Z_{b,y}^\dagger + (1-t)Z_{b,y}^\dagger Z_{b,y}\big) + t\,\mathbb{I}_B \otimes Z_{b,y} Z_{b,y}^\dagger\Big)|\Psi\rangle\right].$$
(And for any $m$-point Gauss–Radau quadrature $\{(t_i, w_i)\}_{i=1}^m$ on $[0, 1]$ with right endpoint $t_m = 1$, replacing $\int_0^1 \frac{dt}{t}(\cdot)$ by $\sum_{i=1}^m \frac{w_i}{t_i}(\cdot)$ yields a rigorous lower bound as well, converging monotonically to the integral as $m \to \infty$.)

By Naimark dilation on $\mathcal{H}_A$, we may assume without loss of generality that Alice's $(d+1)$-outcome measurements $\{M_{a|x}\}_{a \in \mathbb{F}_d \cup \{\perp\}}$ are projective ($M_{a|x}^\dagger = M_{a|x}$, $M_{a|x}M_{a'|x} = \delta_{a,a'}M_{a|x}$, $\sum_{a \in \mathbb{F}_d} M_{a|x} + M_{\perp|x} = \mathbb{I}_A$). For each MUB line $\ell_x$ ($x \in \{0,\dots,d\}$) and each $\mathbf{u} \in \ell_x$, define Alice's discrete Fourier operator
$$U_{\mathbf{u}} := \sum_{a \in \mathbb{F}_d} \chi(\kappa_x(\mathbf{u})\,a)\,M_{a|x}, \qquad U_{\mathbf{0}} := \mathbb{I}_A.$$
These $d^2$ operators on $\mathcal{H}_A$ satisfy exact algebraic relations:
1. $U_{\mathbf{u}}^\dagger = U_{-\mathbf{u}}$ for all $\mathbf{u} \in \mathbb{F}_d^2$ (since $\chi(z)^* = \chi(-z)$ and $M_{a|x}^\dagger = M_{a|x}$).
2. For any $\mathbf{u}, \mathbf{v} \in \ell_x$ on the **same** MUB line: $U_{\mathbf{u}}^\dagger U_{\mathbf{v}} = U_{\mathbf{v} - \mathbf{u}}$ (where $U_{\mathbf{0}|x} := P_x = \sum_{a \in \mathbb{F}_d} M_{a|x}$ is the click projector for basis $x$).
3. Commutation with Eve: $[U_{\mathbf{u}}, Z_{b,y}] = [U_{\mathbf{u}}, Z_{b,y}^\dagger] = 0$.

Expanding $|\Psi\rangle_{ABE} = \sum_{i \in \mathbb{F}_d} |i\rangle_B \otimes |\psi_i\rangle_{AE}$, the matrix-valued Level-1 NPA-MP moment matrix (`arXiv:2608.25915`, Appendix E) on the word set $\mathcal{O} = \{U_{\mathbf{u}}\}_{\mathbf{u} \in \mathbb{F}_d^2} \cup \{Z_{b,y}, Z_{b,y}^\dagger\}_{b,y}$ has $d \times d$ blocks $Y_{v^\dagger w}[i, j] = \langle\psi_i|v^\dagger w|\psi_j\rangle$ satisfying $M_1 \succeq 0$ and $\langle\Psi|P_B \otimes w_{AE}|\Psi\rangle = \operatorname{Tr}[P_B Y_w^T]$. The honest assemblage fixes:
$$Y_{\mathbb{I}} = \frac{1}{d}\mathbb{I}_d, \qquad Y_{U_{\mathbf{u}}} = \frac{\eta\nu}{d} W_{\mathbf{u}}^T \quad (\mathbf{u} \neq \mathbf{0}), \qquad Y_{U_{\mathbf{u}}^\dagger U_{\mathbf{u}}} = Y_{P_x} = \frac{\eta}{d}\mathbb{I}_d \quad (\mathbf{u} \neq \mathbf{0}),$$
and for $\mathbf{u} \neq \mathbf{v}$ on the **same** MUB line $\ell_x$,
$$Y_{U_{\mathbf{u}}^\dagger U_{\mathbf{v}}} = Y_{U_{\mathbf{v}-\mathbf{u}}} = \frac{\eta\nu}{d} W_{\mathbf{v}-\mathbf{u}}^T = \frac{\eta\nu}{d} (W_{\mathbf{u}}^T)^\dagger W_{\mathbf{v}}^T.$$

### 5.2 Exact Clifford Twirling, Unitary Block-Diagonalization, and Permutation Reduction

**Theorem 4 (Exact Closed-Form Level-1 NPA-MP + BFF Bound for All Prime Powers $d \ge 2$).** *For every prime power $d = p^r \ge 2$ and every $(\nu, \eta) \in (0, 1]^2$, any quantum strategy in $\mathcal{F}_{d+1}(\nu, \eta)$ satisfies*
$$\overline{H}(B|E)_\Psi \;\ge\; H_{\mathrm{L1\text{-}BFF}}(d, \nu, \eta) := \inf_{x \in (x_{\min}, x_{\max})} \frac{1}{\ln 2}\int_0^1 \frac{N_0\,(1 - t)}{D_0(x) + D_1(x)\,t + D_2(x)\,t^2}\,dt,$$
*where, setting $P_0 := 1 + (d - 2)\nu - (d - 1)\eta\nu^2 > 0$,*
$$x_{\min} = \frac{(d^2 - 1)\eta^2\nu^2 - \eta\big(1 + (d - 2)\nu\big)}{d}, \qquad x_{\max} = \eta\big(1 + (d - 2)\nu\big),$$
$$N_0 = d(d - 1)\eta^3\nu^2 P_0, \qquad D_0(x) = \eta(x + \eta)P_0, \qquad D_1(x) = \eta(d - 2)(x + \eta\nu)P_0,$$
$$D_2(x) = -d\Big(x^2 - 2(d - 1)\eta^2\nu^2 x + (d - 1)\eta^3\nu^2\big(1 + (d - 2)\nu\big)\Big) = -d\big(x - (d-1)\eta^2\nu^2\big)^2 - N_0.$$
*Moreover, $D(1; x) := D_0(x) + D_1(x) + D_2(x) = d(x_{\max} - x)(x - x_{\min}) > 0$ on $(x_{\min}, x_{\max})$, so the integrand is strictly positive and smooth on $[0, 1]$ with an elementary closed-form antiderivative. Dropping the negative square in $D_2(x)$ and bounding $x \le x_{\max}$ in $D_0, D_1$ cancels $P_0\eta^2$ identically and yields the completely $x$-free closed-form bound*
$$\overline{H}(B|E)_\Psi \;\ge\; H_{\mathrm{elem}}(d, \nu, \eta) := \frac{1}{\ln 2}\int_0^1 \frac{a(1 - t)}{b_0 + b_1 t - a t^2}\,dt = \frac{(r_+ - 1)\log_2\!\left(\frac{r_+ - 1}{r_+}\right) + (1 - r_-)\log_2\!\left(\frac{1 - r_-}{-r_-}\right)}{r_+ - r_-},$$
*where $a = d(d-1)\eta\nu^2$, $b_0 = 2 + (d-2)\nu$, $b_1 = (d-2)(1 + (d-1)\nu)$, and $r_{\pm} = \frac{b_1 \pm \sqrt{b_1^2 + 4 a b_0}}{2a}$ ($r_+ > 1 > 0 > r_-$).*

*Proof.* We give every step with full rigor.

**Step 1 (Clifford twirling of the joint moment matrix).** Fix any feasible strategy $(|\Psi\rangle_{ABE}, \{M_{a|x}\})$ and, for each $t \in (0, 1]$, any choice of Eve operators $\{Z_{b,y}(t)\}$. Form the joint Level-1 moment matrix $M_1(t) \succeq 0$. Notice that the top-left $d^3 \times d^3$ subblock $M_A$ on $\{U_{\mathbf{u}}\}_{\mathbf{u} \in \mathbb{F}_d^2} \otimes \mathbb{C}^d$ depends only on $(|\Psi\rangle, \{M_{a|x}\})$ and is **independent of $t$**. For each $g \in G_d = \mathrm{SL}(2, \mathbb{F}_d)\ltimes\mathbb{F}_d^2$, the unitary $C_g$ acts on $\mathcal{B}(\mathbb{C}^d)$ by $C_g W_{\mathbf{u}} C_g^\dagger = \phi_g(\mathbf{u}) W_{g\mathbf{u}}$, inducing a linear automorphism $\mathcal{T}_g$ of $M_1(t)$ that preserves positivity ($\mathcal{T}_g(M_1) \succeq 0$), all fixed honest moments, projectivity, commutation $[U_{\mathbf{u}}, Z_{b,y}]=0$, and the $G_d$-invariant average objective $\frac{1}{d+1}\sum_{y=0}^d \Phi_t(y)$. Averaging $\overline{M}_1(t) = \frac{1}{|G_d|}\sum_{g \in G_d} \mathcal{T}_g(M_1(t)) \succeq 0$ makes all $(d+1)d$ pairs $(b, y)$ identical, so the average objective equals the single-pair objective at $(b=0, y=0)$ ($N_{0|0} = |0\rangle\langle 0|$) evaluated on the principal $(d^2 + 2)d \times (d^2 + 2)d$ submatrix
$$\overline{M}_1^{(0,0)}(t) = \begin{pmatrix} \overline{M}_A & B(t) \\ B(t)^\dagger & D(t) \end{pmatrix} \succeq 0,$$
where $\overline{M}_A$ is $G_d$-invariant and **independent of $t$**.

**Step 2 (Exact unitary block-diagonalization of $\overline{M}_A$).** Under the Heisenberg–Weyl subgroup $\mathbb{F}_d^2 \subset G_d$, conjugating Bob by $W_{\mathbf{s}}$ multiplies $U_{\mathbf{u}}^\dagger U_{\mathbf{v}}$ by $\chi(\langle\mathbf{s}, \mathbf{v}-\mathbf{u}\rangle)$ and $(W_{\mathbf{u}}^T)^\dagger W_{\mathbf{v}}^T$ by $\chi(-\langle\mathbf{s}, \mathbf{v}-\mathbf{u}\rangle)$. Averaging over $\mathbf{s} \in \mathbb{F}_d^2$ kills all other Weyl components, so every $d \times d$ block of $\overline{M}_A$ has the form $\overline{M}_A[\mathbf{u}, \mathbf{v}] = \widetilde{M}_A[\mathbf{u}, \mathbf{v}]\,(W_{\mathbf{u}}^T)^\dagger W_{\mathbf{v}}^T$ for a scalar matrix $\widetilde{M}_A \in \mathbb{C}^{d^2 \times d^2}$. Applying the $d^3 \times d^3$ block-diagonal unitary $\mathcal{U} := \bigoplus_{\mathbf{u} \in \mathbb{F}_d^2} W_{\mathbf{u}}^T$ gives
$$\mathcal{U}\,\overline{M}_A\,\mathcal{U}^\dagger = \widetilde{M}_A \otimes \mathbb{I}_d \qquad \text{(exact, with zero residual phase factors for both odd and even } p\text{)}.$$
Under $\mathrm{SL}(2, \mathbb{F}_d)$, the phases $\phi_g(\mathbf{u})$ from $U_{\mathbf{u}} \mapsto \phi_g(\mathbf{u})^* U_{g\mathbf{u}}$ and $C_g^T (W_{\mathbf{u}}^T)^\dagger W_{\mathbf{v}}^T (C_g^T)^\dagger$ cancel identically, so $\widetilde{M}_A[\mathbf{u}, \mathbf{v}] = g(\langle\mathbf{u}, \mathbf{v}\rangle)$ for all $\mathbf{u}, \mathbf{v}$ on distinct MUB lines, with $g(-\delta) = g(\delta)^*$ by Hermiticity, while all other entries are fixed: $\widetilde{M}_A[\mathbf{0},\mathbf{0}] = 1/d$, $\widetilde{M}_A[\mathbf{0},\mathbf{v}] = \eta\nu/d$, $\widetilde{M}_A[\mathbf{v},\mathbf{v}] = \eta/d$, and $\widetilde{M}_A[\mathbf{u},\mathbf{v}] = \eta\nu/d$ for $\mathbf{u} \neq \mathbf{v}$ on the same line $\ell_x$.

**Step 3 (Exact $Z$-subgroup dephasing of $B(t)$ and commutation law).** In the $\mathcal{U}$-rotated basis, let the two $d \times d$ blocks of $\mathcal{U} B(t)$ at row $\mathbf{u} \in \mathbb{F}_d^2$ be $L_{\mathbf{u}} := W_{\mathbf{u}}^T Y_{U_{\mathbf{u}}^\dagger Z}$ and $R_{\mathbf{u}} := W_{\mathbf{u}}^T Y_{U_{\mathbf{u}}^\dagger Z^\dagger}$. The $d$-element diagonal subgroup $\{Z(u) : u \in \mathbb{F}_d\} \subset G_d$ fixes $N_{0|0} = |0\rangle\langle 0|$, $\overline{M}_A$, and the objective. Under conjugation by $Z(u)$, $Y_{U_{\mathbf{u}}^\dagger Z} \mapsto \chi(-\langle (u,0), \mathbf{u}\rangle) Z(u)^T Y_{U_{\mathbf{u}}^\dagger Z} (Z(u)^T)^\dagger$; pulling $W_{\mathbf{u}}^T$ past $Z(u)^T$ contributes the exact opposite phase $\chi(+\langle(u,0),\mathbf{u}\rangle)$, so the phases cancel identically and averaging over $u \in \mathbb{F}_d$ projects every $L_{\mathbf{u}}$ and $R_{\mathbf{u}}$ onto **diagonal** matrices in the computational basis $\{|j\rangle : j \in \mathbb{F}_d\}$ without changing $\overline{M}_A$ or the objective.

Next, from $U_{\mathbf{u}}^\dagger = U_{-\mathbf{u}}$ and $[U_{\mathbf{u}}, Z] = 0$, we have $Y_{U_{\mathbf{u}}^\dagger Z^\dagger} = (Y_{U_{-\mathbf{u}}^\dagger Z})^\dagger$. Since $W_{-\mathbf{u}} = W_{\mathbf{u}}^\dagger \implies (W_{-\mathbf{u}}^T)^\dagger = W_{\mathbf{u}}^T$, substituting $Y_{U_{-\mathbf{u}}^\dagger Z} = (W_{-\mathbf{u}}^T)^\dagger L_{-\mathbf{u}} = W_{\mathbf{u}}^T L_{-\mathbf{u}}$ yields the exact commutation law
$$R_{\mathbf{u}} = W_{\mathbf{u}}^T\,L_{-\mathbf{u}}^\dagger\,(W_{\mathbf{u}}^T)^\dagger \qquad \forall \mathbf{u} \in \mathbb{F}_d^2.$$
Because $W_{\mathbf{u}} = \alpha(\mathbf{u}) Z(u)X(v)$ shifts the computational basis by $v = q(\mathbf{u})$ (so $W_{\mathbf{u}}^T |j\rangle\langle j| (W_{\mathbf{u}}^T)^\dagger = |j - q(\mathbf{u})\rangle\langle j - q(\mathbf{u})|$), each diagonal entry obeys
$$R_{\mathbf{u}}[j] = \big(L_{-\mathbf{u}}[j + q(\mathbf{u})]\big)^* \qquad (j \in \mathbb{F}_d).$$

**Step 4 (Exact Schur complement and permutation twirl $T_c$).** The objective in $D(t)$ is $\operatorname{Tr}[W_D(t) D(t)]$ with $W_D(t) = \operatorname{diag}((1-t)|0\rangle\langle 0|,\; t\,\mathbb{I}_d) \succeq 0$. Since $D(t) \succeq B(t)^\dagger \overline{M}_A^{-1} B(t)$ is the sole constraint on $D(t)$ (assuming $\widetilde{M}_A \succ 0$; singular boundaries follow by continuity), the exact minimum over $D(t)$ is attained at $D(t) = B(t)^\dagger \overline{M}_A^{-1} B(t)$, giving $\Phi_t(\widetilde{M}_A) := \inf_{\{L_{\mathbf{u}}\ \mathrm{diag}\}} J_t(\widetilde{M}_A, L)$ where
$$J_t(\widetilde{M}_A, L) = 1 + d\left[2\operatorname{Re}(L_{\mathbf{0}}[0]) + (1 - t)\,\mathbf{l}_0^\dagger \widetilde{M}_A^{-1} \mathbf{l}_0 + t\sum_{j \in \mathbb{F}_d} \mathbf{r}_j^\dagger \widetilde{M}_A^{-1} \mathbf{r}_j\right],$$
with $\mathbf{l}_0[\mathbf{u}] = L_{\mathbf{u}}[0]$ and $\mathbf{r}_j[\mathbf{u}] = R_{\mathbf{u}}[j] = (L_{-\mathbf{u}}[j + q(\mathbf{u})])^*$.

By Schur complement, $(\widetilde{M}_A, \mathbf{v}) \mapsto \mathbf{v}^\dagger \widetilde{M}_A^{-1} \mathbf{v}$ is jointly convex, hence the partial infimum $\Phi_t(\widetilde{M}_A) = \inf_L J_t(\widetilde{M}_A, L)$ is a **convex** function of $\widetilde{M}_A \succ 0$. Now consider for each $c \in \mathbb{F}_d^\times$ the linear bijection $T_c : \mathbb{F}_d^2 \to \mathbb{F}_d^2$, $T_c(u, v) = (cu, v)$, with permutation matrix $P_{T_c}$. Observe that $T_c(\mathbf{0}) = \mathbf{0}$, $T_c(-\mathbf{u}) = -T_c(\mathbf{u})$, $T_c$ preserves $\ell_0$ and permutes $\{\ell_1, \dots, \ell_d\}$, **$q(T_c(\mathbf{u})) = q(\mathbf{u})$ identically**, and $\langle T_c\mathbf{u}, T_c\mathbf{v}\rangle = c\langle\mathbf{u}, \mathbf{v}\rangle$. Thus reindexing $L_{\mathbf{u}} \mapsto L_{T_c^{-1}(\mathbf{u})}$ leaves $J_t$ invariant, so $\Phi_t(P_{T_c}\widetilde{M}_A P_{T_c}^T) = \Phi_t(\widetilde{M}_A)$ for all $c \in \mathbb{F}_d^\times$. By convexity of $\Phi_t$ and the PSD cone, the averaged matrix
$$\overline{\widetilde{M}_A} := \frac{1}{d - 1}\sum_{c \in \mathbb{F}_d^\times} P_{T_c} \widetilde{M}_A P_{T_c}^T \succeq 0$$
is **independent of $t$**, retains all fixed entries, has **constant real** cross-line entry $\bar{g} = \frac{1}{d-1}\sum_{\delta \in \mathbb{F}_d^\times} g(\delta) \in \mathbb{R}$, and satisfies $\Phi_t(\widetilde{M}_A) \ge \Phi_t(\overline{\widetilde{M}_A})$ for every $t \in (0, 1]$. Integrating over $t \in [0, 1]$ gives $\overline{H}(B|E)_\Psi \ge \frac{1}{\ln 2}\int_0^1 \frac{\Phi_t(\overline{\widetilde{M}_A})}{t}\,dt$.

**Step 5 (Exact spectral decomposition and 7-variable analytic elimination).** Let $x := d(d-1)\bar{g}$. The constant-$\bar{g}$ matrix $\overline{\widetilde{M}_A}$ decomposes into three orthogonal invariant subspaces:
1. The $(d+1)(d-2)$-dimensional intra-line traceless subspace $\mathcal{V}_{\mathrm{intra}} = \bigoplus_{x=0}^d \{\mathbf{f} \in \mathbb{C}^{\ell_x} : \sum_{\mathbf{u} \in \ell_x} f_{\mathbf{u}} = 0\}$, with eigenvalue $\lambda_{\mathrm{intra}} = \frac{\eta(1-\nu)}{d} \ge 0$.
2. The $d$-dimensional inter-line traceless subspace $\mathcal{V}_{\mathrm{inter}} = \{\sum_{x=0}^d c_x |e_x\rangle : \sum_x c_x = 0\}$ (where $|e_x\rangle = \frac{1}{\sqrt{d-1}}\sum_{\mathbf{u} \in \ell_x} |\mathbf{u}\rangle$), with eigenvalue
   $$L := \lambda_{\mathrm{inter}}(x) = \frac{\eta(1 + (d-2)\nu) - x}{d} = \frac{x_{\max} - x}{d}.$$
3. The $2$-dimensional symmetric subspace $\operatorname{span}\{|\mathbf{0}\rangle, |E\rangle = \frac{1}{\sqrt{d+1}}\sum_{x=0}^d |e_x\rangle\}$, on which $\overline{\widetilde{M}_A}$ acts as
   $$S_2(x) = \begin{pmatrix} \frac{1}{d} & \sqrt{d^2 - 1}\,\frac{\eta\nu}{d} \\ \sqrt{d^2 - 1}\,\frac{\eta\nu}{d} & A \end{pmatrix}, \qquad A := \frac{\eta(1 + (d-2)\nu) + d x}{d}.$$
Hence $\overline{\widetilde{M}_A} \succeq 0 \iff x \in [x_{\min}, x_{\max}]$.

By convexity and the remaining permutation symmetries of $\overline{\widetilde{M}_A}$ (permuting $\{1, \dots, d-1\}$ on $j \neq 0$, permuting $\{\ell_1, \dots, \ell_d\}$, and taking real parts), the minimizing diagonal $L_{\mathbf{u}}$ is real and depends on just 7 scalars $(x_0, x_1, y_0, y_1, u_0, u_s, u_r)$:
- $L_{\mathbf{0}}$: $x_0$ at $j=0$, $x_1$ at $j \neq 0$;
- $L_{\mathbf{u}}$ ($\mathbf{u} \in \ell_0$): $y_0$ at $j=0$, $y_1$ at $j \neq 0$;
- $L_{\mathbf{u}}$ ($\mathbf{u} \in \ell_x, x \ge 1$): $u_0$ at $j=0$, $u_s$ at $j = q(\mathbf{u})$, and $u_r$ at the remaining $d - 2$ indices $j \notin \{0, q(\mathbf{u})\}$.

Both $\mathbf{l}_0$ and $\mathbf{r}_0$ lie entirely in the 3D subspace $\operatorname{span}\{|\mathbf{0}\rangle, |e_0\rangle, |e_\perp\rangle\}$ (where $|e_\perp\rangle = \frac{1}{\sqrt{d}}\sum_{x=1}^d |e_x\rangle$), while each of the $d - 1$ identical vectors $\mathbf{r}_j$ ($j \in \mathbb{F}_d^\times$) has $|e_x\rangle$-component $\sqrt{d-1}\,w$ with $w = \frac{u_0 + (d-2)u_r}{d-1}$ and squared $\mathcal{V}_{\mathrm{intra}}$-norm $d\frac{d-2}{d-1}(u_0 - u_r)^2$, contributing an intra-line quadratic penalty
$$(d - 1)\cdot \frac{d}{\lambda_{\mathrm{intra}}}\cdot \frac{d - 2}{d - 1}(u_0 - u_r)^2 = \frac{d^2(d - 2)}{\eta(1 - \nu)}(u_0 - u_r)^2.$$
Eliminating $u_s$ (which appears only in $\mathbf{r}_0$, reducing $\mathbf{r}_0^T S_3^{-1}\mathbf{r}_0$ via Schur complement to the top-left $2\times 2$ block of $S_3$), eliminating $(x_1, y_1)$ (which appear only in $\mathbf{r}_j$, giving $\frac{d(d^2-1)}{Ad+L}w^2$), and eliminating $u_r$ (combining two quadratic springs in series to yield $K_{\mathrm{eff}} u_0^2$ with $K_{\mathrm{eff}} = \frac{d^2(d-1)^2(d+1)}{d(Ad+L) + (d-2)(d+1)\eta(1-\nu)}$) leaves an explicit $3\times 3$ quadratic form $2x_0 + \mathbf{v}^T M_{\mathrm{tot}}(t)\mathbf{v}$ whose exact minimum $\Phi_t = 1 - d\,(M_{\mathrm{tot}}(t)^{-1})_{0,0}$ simplifies algebraically (verified symbolically in `verify_all.py`, Module 5) to
$$\frac{\Phi_t(d, \nu, \eta, x)}{t} = \frac{N_0\,(1 - t)}{D_0(x) + D_1(x)\,t + D_2(x)\,t^2},$$
with the exact identities $D_0(x) + D_1(x) + D_2(x) = d(x_{\max} - x)(x - x_{\min})$ and $D_2(x) = -d(x - (d-1)\eta^2\nu^2)^2 - N_0$.

Finally, bounding $x \le x_{\max}$ in $D_0(x), D_1(x)$ and $D_2(x) \le -N_0$ gives $D_0(x) + D_1(x)t + D_2(x)t^2 \le \eta^2 P_0(b_0 + b_1 t - a t^2)$. Dividing numerator and denominator by $\eta^2 P_0 > 0$ and integrating the partial-fraction decomposition of $\frac{a(1-t)}{b_0 + b_1 t - a t^2}$ over $t \in [0, 1]$ yields $H_{\mathrm{elem}}(d, \nu, \eta)$. $\square$

---

## 6. Corollary 5: Universal Strict Simultaneous Noise-and-Loss Separation for ALL Prime Powers $d \ge 2$

**Corollary 5 (Universal Strict Region Separation).** *For every prime power $d = p^r \ge 2$, the positive-key region of the all-matching-bases full-MUB protocol strictly contains the common positive-key region of the two-basis and single-key-basis protocols:*
$$\mathcal{R}_{\mathrm{2\text{-}basis}}(d) = \mathcal{R}_{\mathrm{single}}(d) \;\subsetneq\; \mathcal{R}_{\mathrm{all}}(d) \;\subseteq\; \mathcal{R}_{\mathrm{hon}}(d).$$
*Specifically, at simultaneous loss $\eta = 0.90$ and the exact two-basis zero-key visibility $\nu_2 = \nu_2(d, 0.90)$ (where $r_\infty^{\mathrm{2\text{-}basis}} = r_\infty^{\mathrm{single}} = 0$), every prime power $d \ge 2$ satisfies $r_\infty^{\mathrm{all}}(\nu_2, 0.90) > 0$ (and hence an entire open neighborhood of simultaneous $(\nu, \eta) \in (0, 1)^2$ outside $\mathcal{R}_{\mathrm{2\text{-}basis}}(d)$ certifies strictly positive secret key).*

*Proof.* The inclusion $\mathcal{R}_{\mathrm{all}}(d) \supseteq \mathcal{R}_{\mathrm{2\text{-}basis}}(d)$ holds automatically since averaging the pairwise EUR bound gives $r_\infty^{\mathrm{all}} \ge r_\infty^{\mathrm{2\text{-}basis}}$ everywhere, and $\mathcal{R}_{\mathrm{all}}(d) \subseteq \mathcal{R}_{\mathrm{hon}}(d)$ is Theorem 3. To prove strictness at $\eta = 9/10$ and $\nu = \nu_2(d, 9/10)$, note that on the two-basis zero-key boundary $h_d(\nu_2) = \frac{2\eta - 1}{2\eta}\log_2 d = \frac{4}{9}\log_2 d$, the reconciliation leakage simplifies identically to $\mathrm{leak}_{\mathrm{IR}}^{\leftarrow}(\nu_2, 9/10) = \frac{1}{2}\log_2 d$.

**Case 1: All $d \ge 81$ (elementary 3-step analytic proof).**
Use the exact identity $h_d(\nu) = h_{\mathrm{bin}}(p_0) + (1 - p_0)\log_2(d - 1)$ with $p_0 = \nu + \frac{1-\nu}{d}$, which is strictly decreasing in $\nu \in [0, 1]$.
1. *Upper bound on $\nu_2$:* At $\nu = 0.70$, $p_0 > 0.70$, so $h_{\mathrm{bin}}(p_0) \le h_{\mathrm{bin}}(0.70) < 0.8813$, and $h_d(0.70) < 0.8813 + 0.30\log_2 d$. For all $d \ge 81$, $\log_2 d \ge \log_2 81 \approx 6.33985 > 0.8813 / (\frac{4}{9} - 0.30) \approx 6.1013$, so $h_d(0.70) < \frac{4}{9}\log_2 d$ and hence $\nu_2 < 0.70$ and $c := \frac{9}{10}\nu_2 < 0.63$.
2. *Lower bound on $\nu_2$:* Let $\nu_* = \frac{5}{9} + \frac{0.84}{\log_2 d}$. For all $d \ge 81$, $\nu_* \le \frac{5}{9} + \frac{0.84}{\log_2 81} < 0.6881$, so $p_{0*} = \nu_* + \frac{1-\nu_*}{d} < 0.6936$ and $h_{\mathrm{bin}}(p_{0*}) > h_{\mathrm{bin}}(0.6936) > 0.8890$. Using $\frac{d-1}{d}\log_2(d-1) = \log_2 d - \frac{\log_2 d}{d} - \frac{d-1}{d}\log_2\frac{d}{d-1} \ge \log_2 d - \frac{\log_2 d + 1/\ln 2}{d} \ge \log_2 d - 0.0961$ for $d \ge 81$, we obtain
   $$h_d(\nu_*) > 0.8890 + \left(\frac{4}{9} - \frac{0.84}{\log_2 d}\right)(\log_2 d - 0.0961) > \frac{4}{9}\log_2 d + (0.8890 - 0.84 - 0.0428) = \frac{4}{9}\log_2 d + 0.0062 > \frac{4}{9}\log_2 d.$$
   Hence $\nu_2 > \nu_*$, giving $c = \frac{9}{10}\nu_2 > \frac{1}{2} + \frac{0.756}{\log_2 d}$.
3. *Elementary bound on $H_{\mathrm{elem}}$:* Since $\nu_2 > \frac{1}{2}$, we have $b_1 = (d-2)(1 + (d-1)\nu_2) \le d(d-1)\nu_2$ and $b_0 = 2 + (d-2)\nu_2 \le (d+2)\nu_2$. Setting $\varepsilon(d) := \frac{d+2}{d(d-1)}$ (so $\varepsilon(d) \le \varepsilon(81) = \frac{83}{6480} \approx 0.01281$), dividing numerator and denominator of the integrand of $H_{\mathrm{elem}}$ by $d(d-1)\nu_2$ gives
   $$H_{\mathrm{elem}}(d, \nu_2, \tfrac{9}{10}) \ge \frac{1}{\ln 2}\int_0^1 \frac{c(1-t)}{\varepsilon + t - c t^2}\,dt = \frac{(\tilde{r}_+ - 1)\log_2\big(\frac{\tilde{r}_+-1}{\tilde{r}_+}\big) + (1 - \tilde{r}_-)\log_2\big(\frac{1-\tilde{r}_-}{-\tilde{r}_-}\big)}{\tilde{r}_+ - \tilde{r}_-},$$
   where $\tilde{r}_\pm = \frac{1 \pm \sqrt{1 + 4 c \varepsilon}}{2 c}$. Using $\sqrt{1 + 4c\varepsilon} \le 1 + 2c\varepsilon$, we have $\frac{1}{c} < \tilde{r}_+ \le \frac{1}{c} + \varepsilon$, $0 < -\tilde{r}_- = \frac{\varepsilon}{c\tilde{r}_+} < \varepsilon$, and $\tilde{r}_+ - \tilde{r}_- \le \frac{1 + 2c\varepsilon}{c}$. Therefore:
   - First term: writing $s = 1/\tilde{r}_+ \in (\frac{c}{1 + c\varepsilon}, c)$, since $\frac{\tilde{r}_+ - 1}{\tilde{r}_+ - \tilde{r}_-} \le 1 - s \le (1-c) + c^2\varepsilon$ and $\log_2(1 - s) \ge \log_2(1 - c) < 0$,
     $$\text{Term 1} \ge (1 - c)\log_2(1 - c) + c^2\varepsilon\log_2(1 - c) \ge -\frac{1}{e\ln 2} + 0.63^2\varepsilon(81)\log_2(0.37) > -0.5381.$$
   - Second term: using $1 - \tilde{r}_- > 1$, $-\tilde{r}_- < \varepsilon$, $\frac{c}{1 + 2c\varepsilon} \ge c - 2c^2\varepsilon$, and the fact that $\varepsilon(d)\log_2 d$ and $\frac{d+2}{d-1}$ decrease on $d \ge 81$,
     $$\text{Term 2} \ge \frac{c}{1 + 2c\varepsilon}\log_2\!\left(\frac{1}{\varepsilon}\right) \ge c\log_2 d - 2c^2\varepsilon(81)\log_2 81 - c\log_2\frac{83}{80} > \frac{1}{2}\log_2 d + 0.756 - 0.0980 = \frac{1}{2}\log_2 d + 0.6580.$$
   Summing gives $r_\infty^{\mathrm{all}}(\nu_2, \tfrac{9}{10}) \ge H_{\mathrm{elem}}(d, \nu_2, \tfrac{9}{10}) - \frac{1}{2}\log_2 d > 0.6580 - 0.5381 = +0.1199 > 0$ (exact check: $\ge +0.12005$) for **every** $d \ge 81$.

**Case 2: All 31 prime powers $2 \le d < 81$.**
Evaluating the exact closed-form integral $H_{\mathrm{L1\text{-}BFF}}(d, \nu_2(d, \eta), \eta)$ on every prime power $d \in \{2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31, 32, 37, 41, 43, 47, 49, 53, 59, 61, 64, 67, 71, 73, 79\}$ (verified in `verify_all.py`, Module 7) yields strictly positive certified key rate across all 31 dimensions, with minimum margin $+0.06947$ bits at $\eta = 0.90$ and $+0.05671$ bits at $\eta = 0.80$ (attained at $d = 2$). By continuity of $r_\infty^{\mathrm{all}}$ and $r_\infty^{\mathrm{2\text{-}basis}}$ in $(\nu, \eta)$, each prime power $d \ge 2$ admits a nonempty open simultaneous noise-and-loss region outside $\mathcal{R}_{\mathrm{2\text{-}basis}}(d)$ with strictly positive asymptotic key rate. $\square$

---

## 7. Explicit Unreduced Dual Sum-of-Squares (SOS) Certificates (Zero Symmetry Assumptions)

To provide an independent, completely unreduced verification of Theorem 4 with zero symmetry assumptions on Alice's untrusted Hilbert space or measurements, we explicitly construct finite-dimensional positive semidefinite dual SOS certificates at $m = 8$ Gauss–Radau quadrature nodes $\{(t_i, w_i)\}_{i=1}^8$.

At any stationary parameter $x^*$ where $\frac{d}{dx}\sum_{i=1}^8 \frac{w_i}{t_i\ln 2}\Phi_{t_i}(x) = 0$, for each node $t_i$ let $B_i^*$ be the exact optimal cross-block at $(b=0, y=0)$ and define the explicitly PSD dual matrix
$$S_i := V_i W_D(t_i) V_i^\dagger \succeq 0, \qquad V_i := \begin{pmatrix} -M_A^{-1} B_i^* \\ \mathbb{I}_{2d} \end{pmatrix}, \qquad Q_A^{(i)} := M_A^{-1} B_i^* W_D(t_i) (B_i^*)^\dagger M_A^{-1} \succeq 0.$$
For **any** unreduced feasible moment matrix $M_1^{(0,0)} = \begin{pmatrix} M_A' & B' \\ (B')^\dagger & D' \end{pmatrix} \succeq 0$ (arbitrary dimension, arbitrary unsymmetric cross-MUB moments $M_A'$), expanding $\operatorname{Tr}(S_i M_1^{(0,0)}) \ge 0$ and applying the exact dual stationarity identity $-2\operatorname{Re}\operatorname{Tr}[W_D(t_i)(B_i^*)^\dagger M_A^{-1} B'] = 2\operatorname{Re}(B'_{0,0})$ yields
$$2\operatorname{Re}(B'_{0,0}) + \operatorname{Tr}[W_D(t_i) D'] \ge -\operatorname{Tr}[Q_A^{(i)} M_A'].$$
Summing over $i = 1, \dots, 8$ with weights $\frac{d\,w_i}{t_i\ln 2}$ and averaging over the physical Clifford group $G_d$ (plus complex conjugation) produces a single PSD matrix $Q_A^{\mathrm{sym}}$ whose entries in **all unknown cross-MUB blocks vanish identically** (by stationarity at $x^*$). Hence $\operatorname{Tr}[Q_A^{\mathrm{sym}} M_A']$ depends **solely** on the observed fixed honest assemblage moments and certifies a rigorous lower bound for **every** unreduced quantum strategy:

| Dimension $d$ | Simultaneous $(\nu, \eta)$ | 2-Basis / Single-Key Rate | Dual SOS Size & $\lambda_{\min}(S_i)$ | Max Stationarity Error | Max Unknown Cross-Block Entry | Certified Unreduced SOS $r_\infty^{\mathrm{all}}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $d = 2$ | $(0.85, 0.80)$ | $0$ (`-0.014898`) | $12 \times 12$, $-2.5 \times 10^{-16}$ | $3.4 \times 10^{-15}$ | $3.6 \times 10^{-16}$ (6 blocks) | **$+0.042468 > 0$** |
| $d = 3$ | $(0.83, 0.80)$ | $0$ (`-0.046178`) | $33 \times 33$, $-4.3 \times 10^{-16}$ | $3.2 \times 10^{-15}$ | $6.5 \times 10^{-17}$ (54 blocks) | **$+0.089351 > 0$** |

*(Verified in `verify_all.py`, Module 6, including direct invariance tests against random arbitrary unsymmetric cross-MUB blocks.)*

---

## 8. Tight Quantitative Comparison Across Dimensions and Click-Projector Refinement

### 8.1 Critical Visibility and Efficiency Tables ($d \in \{2, 3, 4, 5, 7, 8, 9, 11\}$)

Tables I and II below directly compare all three protocols across simultaneous noise and loss (directly corresponding to Tables I and II of `arXiv:2607.08709`, where min-entropy bounds had failed to beat the two-basis EUR protocol). Here `2-Basis / Single-Key` is **exact** (Theorems 1 & 2), `All-Bases LB` is our **certified closed-form Level-1 NPA-MP + BFF lower bound** (Theorem 4), and `All-Bases UB` is our **honest erasure-purification upper bound** (Theorem 3):

**Table I: Critical visibility $\nu_{\mathrm{cr}}(\eta)$ (lower is more noise-tolerant; $q_{\mathrm{cr}} = 1 - \nu_{\mathrm{cr}}$)**

| $d$ | $\eta = 1.00$ (2b/1k \| All LB \| All UB) | $\eta = 0.90$ (2b/1k \| All LB \| All UB) | $\eta = 0.80$ (2b/1k \| All LB \| All UB) | $\eta = 0.70$ (2b/1k \| All LB \| All UB) |
| :---: | :---: | :---: | :---: | :---: |
| $2$ | `0.77994` \| **`0.75301`** \| `0.74761` | `0.81519` \| **`0.79074`** \| `0.78634` | `0.85510` \| **`0.83440`** \| `0.83080` | `0.90032` \| **`0.88541`** \| `0.88208` |
| $3$ | `0.76081` \| **`0.71718`** \| `0.71291` | `0.79814` \| **`0.75846`** \| `0.75513` | `0.84077` \| **`0.80685`** \| `0.80426` | `0.88959` \| **`0.86423`** \| `0.86186` |
| $4$ | `0.74761` \| **`0.69446`** \| `0.69102` | `0.78634` \| **`0.73789`** \| `0.73532` | `0.83080` \| **`0.78917`** \| `0.78726` | `0.88208` \| **`0.85047`** \| `0.84876` |
| $5$ | `0.73767` \| **`0.67858`** \| `0.67574` | `0.77742` \| **`0.72348`** \| `0.72142` | `0.82324` \| **`0.77673`** \| `0.77528` | `0.87635` \| **`0.84073`** \| `0.83944` |
| $7$ | `0.72322` \| **`0.65753`** \| `0.65547` | `0.76443` \| **`0.70433`** \| `0.70291` | `0.81219` \| **`0.76013`** \| `0.75920` | `0.86794` \| **`0.82764`** \| `0.82684` |
| $8$ | `0.71769` \| **`0.65010`** \| `0.64830` | `0.75944` \| **`0.69755`** \| `0.69634` | `0.80794` \| **`0.75424`** \| `0.75347` | `0.86468` \| **`0.82297`** \| `0.82232` |
| $9$ | `0.71291` \| **`0.64396`** \| `0.64237` | `0.75513` \| **`0.69194`** \| `0.69089` | `0.80426` \| **`0.74935`** \| `0.74871` | `0.86186` \| **`0.81908`** \| `0.81854` |
| $11$ | `0.70500` \| **`0.63434`** \| `0.63305` | `0.74798` \| **`0.68313`** \| `0.68231` | `0.79814` \| **`0.74166`** \| `0.74118` | `0.85716` \| **`0.81295`** \| `0.81255` |

**Table II: Critical detection efficiency $\eta_{\mathrm{cr}}(\nu)$ (lower is more loss-tolerant)**

| $d$ | $\nu = 1.00$ (All 3 EXACT) | $\nu = 0.95$ (2b/1k \| All LB \| All UB) | $\nu = 0.90$ (2b/1k \| All LB \| All UB) | $\nu = 0.80$ (2b/1k \| All LB \| All UB) |
| :---: | :---: | :---: | :---: | :---: |
| $2$ | `0.50000` | `0.60144` \| **`0.59212`** \| `0.58485` | `0.70067` \| **`0.67409`** \| `0.66808` | `0.94161` \| **`0.87749`** \| `0.86774` |
| $3$ | `0.50000` | `0.59106` \| **`0.57650`** \| `0.57131` | `0.68028` \| **`0.64549`** \| `0.64155` | `0.89534` \| **`0.81319`** \| `0.80808` |
| $4$ | `0.50000` | `0.58485` \| **`0.56827`** \| `0.56435` | `0.66808` \| **`0.63080`** \| `0.62797` | `0.86774` \| **`0.78096`** \| `0.77783` |
| $5$ | `0.50000` | `0.58059` \| **`0.56317`** \| `0.56005` | `0.65973` \| **`0.62177`** \| `0.61959` | `0.84889` \| **`0.76142`** \| `0.75932` |
| $7$ | `0.50000` | `0.57496` \| **`0.55710`** \| `0.55491` | `0.64871` \| **`0.61109`** \| `0.60962` | `0.82411` \| **`0.73859`** \| `0.73745` |
| $8$ | `0.50000` | `0.57297` \| **`0.55513`** \| `0.55323` | `0.64480` \| **`0.60761`** \| `0.60636` | `0.81535` \| **`0.73125`** \| `0.73036` |
| $9$ | `0.50000` | `0.57131` \| **`0.55355`** \| `0.55188` | `0.64155` \| **`0.60485`** \| `0.60375` | `0.80808` \| **`0.72542`** \| `0.72470` |
| $11$ | `0.50000` | `0.56867` \| **`0.55119`** \| `0.54984` | `0.63641` \| **`0.60068`** \| `0.59981` | `0.79659` \| **`0.71670`** \| `0.71620` |

### 8.2 Click-Projector Refinement near $\eta \to (1/2)^+$ ($d = 2$)

In the high-loss, near-noiseless regime ($\eta \to 0.5^+$, $\nu \to 1^-$), including Alice's click projectors $\{P_x\}_{x=0}^d$ alongside $\{U_{\mathbf{u}}\}$ inside the Level-1 moment matrix strictly tightens the lower bound (preserving the exact $\mathcal{U}$-block-diagonalization into a $7 \times 7$ scalar matrix for $d = 2$ with 3 real parameters $(\alpha, p, q)$). At the exact two-basis zero-key boundary for $d = 2$ (verified in `verify_all.py`, Module 8):
- $\eta = 0.60, \nu_2 = 0.950753$: $r_\infty^{\mathrm{all}} \ge +0.027109 > 0$ ($96.7\%$ of $r_{\mathrm{hon}} = +0.028040$),
- $\eta = 0.55, \nu_2 = 0.976898$: $r_\infty^{\mathrm{all}} \ge +0.013988 > 0$ ($90.2\%$ of $r_{\mathrm{hon}} = +0.015510$),
- $\eta = 0.52, \nu_2 = 0.991789$: $r_\infty^{\mathrm{all}} \ge +0.003783 > 0$ (vs $r_{\mathrm{hon}} = +0.006802$).

### 8.3 Asymptotic Tightness ($d \to \infty$)

At the two-basis zero-key boundary for $\eta = 0.80$, the ratio $r_{\mathrm{L1\text{-}BFF}}^{\mathrm{all}} / r_{\mathrm{hon}}$ converges rapidly to $1$: `0.86604` ($d=2$), `0.93992` ($d=3$), `0.97640` ($d=5$), `0.99425` ($d=11$), `0.99989` ($d=101$), `0.999996` ($d=1009$), and `1.000000` ($d=10^6+3$). Thus for high-dimensional prime-power systems, one-sided device-independent all-matching-bases MUB-QKD asymptotically recovers the **full device-dependent** $(d+1)$-MUB key rate and simultaneous noise-and-loss tolerance!

---

## 9. Scope and Sources

- All theorems are proved for the standard complete sets of $d + 1$ finite-field stabilizer (Wootters–Fields / Klappenecker–Rötteler) MUBs in every prime-power dimension $d = p^r \ge 2$ (unique up to unitary equivalence for $d \in \{2, 3, 4, 5\}$), matching the exact MUB constructions of the source papers.
- Primary sources opened and verified:
  - M. Mothsara, S. Goel, B. Ghosh, V. Srivastav, W. McCutcheon, M. Malik, and G. Murta, *Robust One-Sided Device-Independent Quantum Key Distribution via High-Dimensional Steering*, `https://arxiv.org/abs/2607.08709` (2026).
  - A. Bluhm, G. Koßmann, M. Sandfuchs, R. Schwonnek, G. Viola, and R. Wolf, *Computing key rates for one-sided device-independent quantum key distribution*, `https://arxiv.org/abs/2608.25915` (2026).
