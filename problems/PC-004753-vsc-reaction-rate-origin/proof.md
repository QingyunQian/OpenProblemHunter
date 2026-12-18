# Microscopic Origin of a Local Reaction-Rate Change under Collective Vibrational Strong Coupling (PC-004753)

## Executive Summary and Main Verdict

We test from first principles whether equilibrium collective vibrational strong coupling (VSC) in an infrared optical cavity without external pumping ($T_{\mathrm{cav}} = T_{\mathrm{mol}} = T$) can account for reported $O(1)$ per-reactant ground-state reaction-rate changes, and we determine the exact dependence of the per-reactant rate ratio $k_{\mathrm{cav}}/k_{\mathrm{ctrl}}$ (relative to matched off-resonant and cavity-free controls) on detuning $\omega_c - \omega_0$, molecule number $N$, molecular density $\rho = N/V$, cavity geometry $(L, m_z, Q, z_0)$, solvent friction, and temperature $T$.

We analyze **both** canonical ground-state benchmark architectures posed across the VSC literature:
1. **Benchmark Model I (Pauli–Fierz Vibrational Coupling to a Reactive Double Well):** A quartic ground-state double-well reaction coordinate $R$ ($\omega_b = 1000\;\mathrm{cm}^{-1}$, $E_b = 2250$ and $3400\;\mathrm{cm}^{-1}$, anharmonic vibrational doorway transition $\omega_{0\to 1} = 1189.7$ and $1283.8\;\mathrm{cm}^{-1}$) coupled to $N$ surrounding molecular oscillators and lossy cavity mode(s) under the exact dipole-gauge Pauli–Fierz Hamiltonian (retaining the exact dipole self-energy $H_{\mathrm{DSE}}$), in both **direct reactive-mode VSC** (Topology I-A) and **cooperative solvent/spectator-mediated VSC** (Topology I-B), extended to **full 3D multimode planar Fabry–Pérot electrodynamics** with collective dielectric dispersion $\varepsilon(\omega)$ [1, 3, 11–20].
2. **Benchmark Model II (Collective Vibrationally-Resolved London Dispersion Catalysis):** The asymmetric double-well reaction modulated by state-dependent intermolecular London dispersion $\hat{C}_6 = (2\hbar\omega_{eg})^{-1}\mu_{eg}(\hat{x}_A)^2\mu_{eg}(\hat{x}_B)^2$ between neighboring molecules $A$ and $B$ inside an $N$-molecule cavity ($\omega_g \approx 550\;\mathrm{cm}^{-1}$, $V_G^\ddagger = 1500\;\mathrm{cm}^{-1}$, $V' = 1000\;\mathrm{cm}^{-1}$, $Q = 86.2$, $\tau_v = 50\;\mathrm{ps}$, $T = 300\;\mathrm{K}$), directly resolving the collective-limit open question posed in Ref. [2].

### Principal Findings (Theorems 1–4)

1. **Theorem 1 (Static Energetic No-Go — Exact Classical TST Invariance & Quantum $O(1/N)$ Bound):**
   - Retaining $H_{\mathrm{DSE}}$, exact Gaussian integration over cavity phase space proves that the classical potential of mean force and transition-state-theory (TST) rate are **identically invariant** to cavity coupling ($\Delta\Delta F^\ddagger_{\mathrm{cl}} \equiv 0$, $k_{\mathrm{TST}}^{\mathrm{cl,cav}}/k_{\mathrm{TST}}^{\mathrm{cl,free}} \equiv 1$) for arbitrary $N, M, \omega_c, \Omega_R, T$.
   - The exact quantum Matsubara/harmonic TST free-energy shift $\Delta\Delta F^\ddagger_{\mathrm{qTST}}$ is **strictly non-resonant** (monotonically decreasing with $\omega_c$) and scales strictly as **$O(1/N)$** per reactant at fixed collective Rabi splitting $\Omega_R \propto \sqrt{\rho}$ ($\beta\Delta\Delta F^\ddagger_{\mathrm{qTST}} = 6.82 \times 10^{-3} / N$ at $\Omega_R = 100\;\mathrm{cm}^{-1}$, $T = 300\;\mathrm{K}$). Static barrier energetics cannot produce sharp resonant $O(1)$ rate modifications.

2. **Theorem 2 (Exact Collective Schur-Complement Effective Bath & Cooperative Overlap Factorization):**
   Eliminating the $N$ coupled molecular modes and lossy cavity mode(s) exactly yields the Generalized Langevin friction kernel $\hat{\eta}_{\mathrm{eff}}(z)$ and spectral density $J_{\mathrm{eff}}(\omega)$ seen by one reacting molecule, checked directly against first-principles $(N+1)$-body Langevin Bennett–Chandler reactive-flux MD and full-Hilbert-space quantum Lindblad master equations:
   - **Direct VSC (Topology I-A):** At fixed $\Omega_R$, the cavity-induced friction kernel scales strictly as $O(1/N)$ and develops a collective polariton stop-band at $\omega_0$. Both barrier-top Grote–Hynes recrossing ($1 - \kappa_{\mathrm{GH}}/\kappa_{\mathrm{free}} = 0.149/N$ at $\Omega_R = 0.8\omega_b$), classical Pollak–Grabert–Hänggi (PGH) energy diffusion ($\kappa_{\mathrm{PGH}}/\kappa_{\mathrm{free}} - 1 = 1.256/N$), and quantum vibrational-doorway activation ($2.97\times$ enhancement at $N=1$, collapsing immediately to $1.058\times$ upon adding a single resonant spectator with $\Omega_R = 60\;\mathrm{cm}^{-1}$) vanish as **$O(1/N)$**.
   - **Cooperative VSC (Topology I-B — Exact Overlap Factorization Theorem):** For arbitrary solute–solvent coupling vector $\mathbf{C} = (C_1, \dots, C_N)$ and light–matter coupling vector $\boldsymbol{\chi} = (\chi_1, \dots, \chi_N)$, the effective bath factorizes identically as
     $$\hat{\eta}_{\mathrm{coop}}(z) = \alpha_{\mathrm{overlap}}\,\hat{\eta}_{\mathrm{bright}}(z; \omega_c, \Omega_R, \gamma_c, \gamma_v) + (1 - \alpha_{\mathrm{overlap}})\,\hat{\eta}_{\mathrm{dark}}(z; \gamma_v), \qquad \alpha_{\mathrm{overlap}} \equiv \frac{(\mathbf{C}\cdot\boldsymbol{\chi})^2}{\|\mathbf{C}\|^2\,\|\boldsymbol{\chi}\|^2} \in [0, 1].$$
     While the idealized infinite-range aligned limit ($\alpha_{\mathrm{overlap}} = 1$) yields sharp resonant $O(1)$ suppression ($k_{\mathrm{res}}/k_{\mathrm{free}} = 0.395$ in exact quantum Lindblad, $0.405$ in FGR, generating purely kinetic apparent Eyring shifts $\Delta\Delta H^\ddagger = -3.51\;\mathrm{kJ\,mol^{-1}}$, $\Delta\Delta S^\ddagger = -19.3\;\mathrm{J\,mol^{-1}\,K^{-1}}$), **either** short-range solvation locality ($N_{\mathrm{loc}}$ solvation-shell neighbors out of $N$ cavity molecules $\implies \alpha_{\mathrm{overlap}} \le N_{\mathrm{loc}}/N$) **or** isotropic orientational disorder (sign-flip & exchangeability symmetry $\implies \mathbb{E}[\alpha_{\mathrm{overlap}}] = 1/N$ **identically for every finite $N \ge 1$ and arbitrary $\mathbf{C}$**) restores the $(N-1)$ dark-mode reservoir and collapses single-mode rate changes strictly to **$O(1/N)$**.

3. **Theorem 3 (Full 3D Multimode Planar Fabry–Pérot Electrodynamics & Intensive $1/N_{\mathrm{eff}}$ Bound):**
   Summing over all 3D Fabry–Pérot wavevectors $\mathbf{k}_\parallel$, longitudinal orders $m_z$, and TE/TM polarizations via the exact contour-deformed Sommerfeld dyadic Green's function (verified to $< 5\times 10^{-4}$ against the exact PEC parallel-plate formula) cancels the lateral area $A$ identically and replaces $1/N$ with the strictly intensive inverse cubic-wavelength molecule number $1/N_{\mathrm{eff}} = [\rho(\lambda_0/n_c)^3]^{-1}$:
   $$\Gamma_0(\omega_0) = \frac{2\pi}{N_{\mathrm{eff}}}\,\frac{\Omega_R^2}{\omega_0}, \qquad \left|\frac{\Delta k_{\mathrm{FP}}}{k_{\mathrm{bulk}}}\right| \lesssim \frac{|\Delta F_P(L, \Omega_R, Q, z_0)|\,\Gamma_0(\omega_0)}{\gamma_v} \le \frac{6\pi}{N_{\mathrm{eff}}}\,\frac{\Omega_R^2}{\omega_0 \gamma_v}.$$
   While 3D Fabry–Pérot geometry reproduces the qualitative normal-incidence cutoff signature ($k_\parallel = 0$, $L = m_z\lambda_0/(2n_c)$) and axial standing-wave profile $\sin^2(m_z\pi z_0/L)$, the planar Purcell factor is universally bounded ($F_P^{\max} = 3$ independent of $Q$) and is further damped by collective optical thickness inside the polariton absorption band ($\mathrm{Im}\,\varepsilon(\omega_0) \propto \Omega_R^2/(\omega_0\gamma_v)$). At macroscopic IR VSC conditions ($N_{\mathrm{eff}} \sim 10^{11}\text{--}10^{12}$), the per-reactant rate modification is strictly bounded by **$|\Delta k_{\mathrm{FP}}/k_{\mathrm{bulk}}| \sim 10^{-12}\text{--}10^{-10}$** — **9 to 11 orders of magnitude below** reported $O(1)$ experimental shifts, matching stringent null replications [9, 10]. By contrast, the same first-principles expression yields genuine $O(1)$ resonant rate changes in sub-wavelength nanocavities ($V_{\mathrm{eff}} \sim 10\text{--}30\;\mathrm{nm}^3$, $N_{\mathrm{eff}} \lesssim 10^2$).

4. **Theorem 4 (Exact Non-Secular Resolution of Collective London-Dispersion Catalysis [2]):**
   Solving the full non-secular $(N+1)$-mode open quantum Lindblad master equation of Ref. [2] without the secular approximation or excitation-manifold truncation (via exact Lyapunov covariance + Quantum Regression Theorem + 4D complex-symmetric Gauss–Hermite Wick expansion, verified against direct full-Fock-space Liouvillian propagation to $\sim 10^{-3}$), we resolve the collective-limit open question of Ref. [2]:
   - **Diagonal-vs-Coherence Variance Conservation:** Although the eigenstate-diagonal variance $\mathrm{Var}_{\mathrm{eig}}(\hat{C}_6)$ indeed drops and plateaus at $\sim 0.25\times$ the cavity-free value all the way to $N = 1024$ (extending Fig. 8 of Ref. [2] analytically beyond $N=26$) due to dark-state semilocalization ($\mathrm{IPR}_A \approx 0.22\text{--}0.28$), the **true quantum thermal variance** of the slow dispersion envelope $\mathrm{Var}_{\mathrm{true}}(\hat{C}_6^{(0)}) = \mathrm{Var}_{\mathrm{eig}} + \mathrm{Var}_{\mathrm{coh}}$ shifts strictly as $1 + 0.0242/N \to 1$. The entire $O(1)$ drop in $\mathrm{Var}_{\mathrm{eig}}$ is transferred identically into off-diagonal coherences between near-degenerate dark states separated by $\Delta E \sim \sigma/N \ll \gamma_v$.
   - **Exact Non-Secular Dynamics & Crossover Scale $N_\star$:** While reproducing the exact $N = 2$ resonant enhancement ($\sim 42\text{--}50\%$ across low, turnover, and high solvent friction, plus $Q$-factor suppression) of Ref. [2], exact Schur-complement non-secular dynamics identifies a large pre-asymptotic crossover scale
     $$N_\star = \frac{g_A^2}{\overline{g^2}} \frac{\Omega_R^2 / (2\gamma_v)}{\kappa/2 + \mathrm{Im}[-\Pi_{\mathrm{cav}}(\omega_A)]} \approx 350 \quad (\text{driven by }\sigma/\gamma_v \approx 51),$$
     above which the per-reactant fluctuating-barrier rate enhancement collapses strictly as **$k_{\mathrm{res}}/k_{\mathrm{free}} - 1 = O(N_\star / N) \to 0$** ($4.3\times 10^{-4}$ at $N = 65{,}536$; $\lesssim 10^{-7}$ at macroscopic $N \gtrsim 10^9$).

**Overall Verdict:** Within equilibrium, unpumped, non-relativistic Pauli–Fierz QED (including full 3D multimode Fabry–Pérot electrodynamics, dipole self-energy, cavity loss, quantum vibrational-doorway kinetics, and collective vibrationally-resolved London dispersion), **collective VSC cannot account for reported $O(1)$ per-reactant rate changes in macroscopic, isotropic Fabry–Pérot cavities**. Genuine $O(1)$ resonant modifications arise only in few-molecule/nanocavity environments ($N_{\mathrm{eff}} \lesssim N_\star$) or if macroscopic spatial/orientational coherence ($\alpha_{\mathrm{overlap}} = O(1)$), non-equilibrium radiation/thermal driving, or non-perturbative correlated phase-transition physics beyond Gaussian/second-order perturbation theory intervenes.

---

## 1. First-Principles Microscopic Formulation

### 1.1 Exact Dipole-Gauge Pauli–Fierz Hamiltonian (Benchmark Model I)

Consider one reacting molecule with mass-weighted reaction coordinate $R$ on an electronic ground-state ($S_0$) symmetric quartic double-well potential energy surface,
$$V(R) = \frac{\omega_b^4}{16 E_b} R^4 - \frac{1}{2}\omega_b^2 R^2 + E_b, \qquad R_\pm = \pm\frac{\sqrt{4 E_b}}{\omega_b}, \qquad \omega_{\mathrm{well}} = \sqrt{2}\,\omega_b, \tag{1}$$
surrounded by $N_s$ IR-active non-reacting molecular vibrational modes $\{q_n\}_{n=1}^{N_s}$ (mass-weighted, frequencies $\{\omega_n\}$) inside an infrared cavity supporting $M$ transverse electromagnetic modes $\{q_\alpha, p_\alpha\}_{\alpha=1}^M$ (frequencies $\{\omega_\alpha\}$) at thermal equilibrium $T = (k_B\beta)^{-1}$ with no external pumping.

In the Power–Zienau–Woolley (dipole) gauge under the long-wavelength mode projection [11, 12, 16, 21], the exact Pauli–Fierz Hamiltonian retaining the complete dipole self-energy ($H_{\mathrm{DSE}}$) is
$$\hat{H}_{\mathrm{PF}} = \underbrace{\frac{\hat{P}_R^2}{2} + V(\hat{R})}_{\hat{H}_R} + \sum_{n=1}^{N_s}\left[\frac{\hat{P}_n^2}{2} + \frac{1}{2}\omega_n^2\left(\hat{q}_n - \frac{C_n}{\omega_n^2}\hat{R}\right)^2\right] + \sum_{\alpha=1}^M \left[\frac{\hat{p}_\alpha^2}{2} + \frac{1}{2}\omega_\alpha^2\left(\hat{q}_\alpha + \frac{1}{\omega_\alpha}\hat{\mathcal{D}}_\alpha\right)^2\right] + \hat{H}_{\mathrm{bath}}, \tag{2}$$
where the collective dipole projection onto cavity mode $\alpha$ is
$$\hat{\mathcal{D}}_\alpha = \omega_\alpha\!\left(\chi_{\alpha,R}\hat{R} + \sum_{n=1}^{N_s}\chi_{\alpha,n}\hat{q}_n\right), \qquad \chi_{\alpha,i} \equiv \frac{\mu_i'}{\omega_\alpha\sqrt{\varepsilon V}}\,(\hat{\mathbf{e}}_\alpha\cdot\hat{\mathbf{u}}_i)\,u_\alpha(\mathbf{r}_i). \tag{3}$$
Here $\mu_i' = (\partial\mu_i/\partial q_i)_0$ is the mass-weighted dipole derivative, $\varepsilon = n_c^2 \varepsilon_0$ is the background permittivity, $V = A L$ is the cavity quantization volume, $\hat{\mathbf{e}}_\alpha\cdot\hat{\mathbf{u}}_i = \cos\varphi_{\alpha,i}$ encodes dipole orientation, and $u_\alpha(\mathbf{r}_i)$ is the spatial mode profile (e.g., $\sqrt{2}\sin(m_z \pi z_i / L)$ for a Fabry–Pérot standing wave). The environment $\hat{H}_{\mathrm{bath}}$ consists of independent Caldeira–Leggett harmonic baths at temperature $T$ imparting local solvent friction $\gamma_0$ on $R$, homogeneous vibrational damping $\gamma_v$ on each $q_n$, and far-field radiative cavity loss $\gamma_c = \omega_c/Q = \tau_c^{-1}$ on each cavity mode $q_\alpha$.

We treat both canonical coupling topologies:
- **Topology I-A (Direct Reactive-Mode VSC):** $C_n = 0$, $\chi_R \neq 0$, with $N - 1$ identical or disordered spectator modes ($N_s = N - 1$) coupled to the same cavity mode(s). At fixed molecular number density $\rho = N/V$, the single-molecule coupling scales as $\chi_i \propto 1/\sqrt{V} = \sqrt{\rho/N}$, keeping the collective Rabi splitting intensive:
  $$\Omega_R^2 \equiv \omega_c^2 \sum_{i=1}^N \chi_i^2 = \frac{\rho\,\mu'^2}{3\varepsilon}\,\overline{u^2} = \frac{2\rho\,\omega_0\,\mu_{01}^2}{3\varepsilon\hbar}\,\overline{u^2} \quad (\text{independent of } A, L, N). \tag{4}$$
- **Topology I-B (Cooperative Solvent/Spectator-Mediated VSC [3, 14, 20]):** $\chi_R = 0$, while $R$ couples to $N$ solvent/spectator modes with coupling vector $\mathbf{C} = (C_1, \dots, C_N)$ (total solute–solvent reorganization energy $\Lambda = \sum_{n=1}^N C_n^2/(2\omega_0^2)$) and the cavity couples via $\boldsymbol{\chi} = (\chi_1, \dots, \chi_N)$.

**Exact Polariton Splitting to All Orders (Verified in Part 1B of `verify_all.py`):** For $N$ resonant modes ($\omega_n = \omega_c = \omega_0$, $\sum_n \chi_n^2 = N\chi^2$), transforming to the collective bright coordinate $Q_B = (\sum_n \chi_n q_n)/\sqrt{\sum_n \chi_n^2}$ yields the $2\times 2$ mass-weighted Hessian
$$K_B = \begin{pmatrix} \omega_0^2 + N\chi^2\omega_0^2 & \sqrt{N}\chi\omega_0^2 \\ \sqrt{N}\chi\omega_0^2 & \omega_0^2 \end{pmatrix}, \qquad \det(K_B) = \omega_0^4, \qquad \mathrm{Tr}(K_B) = \omega_0^2(2 + N\chi^2). \tag{5}$$
Because $\det(K_B) = \omega_0^4$ identically (the DSE prevents any superradiant softening), the exact polariton eigenfrequencies satisfy $\omega_+\omega_- = \omega_0^2$ and
$$(\omega_+ - \omega_-)^2 = \mathrm{Tr}(K_B) - 2\sqrt{\det(K_B)} = N\chi^2\omega_0^2 \implies \omega_+ - \omega_- = \sqrt{N}\,\chi\,\omega_0 = \Omega_R \tag{6}$$
exactly to all orders in $\chi$ without the rotating-wave approximation (RWA). In the RWA limit ($\Omega_R \ll \omega_0$), the single-molecule coupling is $g_i = \frac{1}{2}\chi_i\omega_0$, giving $\Omega_R = 2\sqrt{\sum_i g_i^2}$.

### 1.2 Benchmark Model II: Collective Vibrationally-Resolved London Dispersion [2]

To test whether VSC-modified intermolecular electron correlations can overcome the $1/N$ barrier, we also analyze the exact benchmark of Fiechter & Richardson [2]: $N$ molecular vibrational modes $\hat{a}_1, \dots, \hat{a}_N$ coupled in the RWA to a single lossy cavity mode $\hat{a}_0 \equiv \hat{a}_c$,
$$\hat{H}_{\mathrm{LD}} = \hbar\omega_c\left(\hat{a}_c^\dagger\hat{a}_c + \tfrac{1}{2}\right) + \sum_{i=1}^N \hbar\omega_i\left(\hat{a}_i^\dagger\hat{a}_i + \tfrac{1}{2}\right) + \sum_{i=1}^N \hbar g_i\left(\hat{a}_c^\dagger\hat{a}_i + \hat{a}_c\hat{a}_i^\dagger\right), \tag{7}$$
subject to the **exact non-secular Lindblad master equation** (Supplemental Material Eq. (S6) of Ref. [2]),
$$\dot{\hat{\rho}} = -\frac{i}{\hbar}[\hat{H}_{\mathrm{LD}}, \hat{\rho}] + \sum_{i=0}^N \frac{\gamma_i}{2}\Big[(\bar{n}_i + 1)\big(2\hat{a}_i\hat{\rho}\hat{a}_i^\dagger - \{\hat{a}_i^\dagger\hat{a}_i, \hat{\rho}\}\big) + \bar{n}_i\big(2\hat{a}_i^\dagger\hat{\rho}\hat{a}_i - \{\hat{a}_i\hat{a}_i^\dagger, \hat{\rho}\}\big)\Big], \tag{8}$$
with $\gamma_0 = \kappa = \omega_c/Q$ ($Q = 86.2$), $\gamma_{i \ge 1} = \gamma_v$ fixed by $[\gamma_v(\bar{n}(\omega_g) + 1)]^{-1} = 50\;\mathrm{ps}$ at $\omega_g = 550\;\mathrm{cm}^{-1}$, $T = 300\;\mathrm{K}$ ($\bar{n} = 0.07703$, $\kappa = 6.3805\;\mathrm{cm}^{-1}$, $\gamma_v = 0.09858\;\mathrm{cm}^{-1}$), Gaussian frequency disorder $\omega_i \sim \mathcal{N}(550, 5^2)\;\mathrm{cm}^{-1}$ ($\omega_A = 549.96\;\mathrm{cm}^{-1}$, $\omega_B = 555.23\;\mathrm{cm}^{-1}$), and orientational/positional disorder $g_i = g_c \hat{u}_{z,i}\sin(\pi a_i)$ ($i \ge 3$, $g_A = g_B = g_c$). Nearby molecules $A$ and $B$ interact via the vibrationally-resolved London dispersion operator (setting $2\hbar\omega_{eg} = 1\;\mathrm{a.u.}$),
$$\hat{C}_6 = \mu_{eg}(\hat{x}_A)^2\,\mu_{eg}(\hat{x}_B)^2, \qquad \mu_{eg}(x) = 7\times 10^{-5}(120 + x)^2 + 0.018\,x, \tag{9}$$
which modulates the barrier of molecule $A$'s asymmetric reactive double-well potential:
$$V(R; C_6) = V^\ddagger(C_6)\left(\frac{R^2}{x_0^2} - 1\right)^2 - c R, \qquad V^\ddagger(C_6) = V_G^\ddagger - V'\left(\frac{C_6}{C_{6,G}} - 1\right), \tag{10}$$
with $x_0 = 85\;\mathrm{a.u.}$, $c = 10^{-5}\;\mathrm{a.u.}$, $V_G^\ddagger = 1500\;\mathrm{cm}^{-1}$, and $V' = 1000\;\mathrm{cm}^{-1}$.

---

## 2. Theorem 1: Static Energetic (TST) No-Go and Quantum $O(1/N)$ Bound

### Theorem 1A (Exact Classical TST Invariance)
*For the exact Pauli–Fierz Hamiltonian (2) with arbitrary $N \ge 1$, mode count $M \ge 1$, detunings $\{\omega_\alpha\}$, couplings $\{\chi_{\alpha,i}\}$, and arbitrary nonlinear dipole functions $\mathcal{D}_\alpha(R, \mathbf{q})$, the classical potential of mean force $W_{\mathrm{cl}}(R)$ and classical TST rate $k_{\mathrm{TST}}^{\mathrm{cl}}$ are identically independent of cavity coupling:*
$$W_{\mathrm{cl}}^{\mathrm{cav}}(R) - W_{\mathrm{cl}}^{\mathrm{free}}(R) \equiv 0, \qquad \frac{k_{\mathrm{TST}}^{\mathrm{cl,cav}}}{k_{\mathrm{TST}}^{\mathrm{cl,free}}} \equiv 1. \tag{11}$$

**Proof.** In the classical canonical partition function at fixed $R$, the cavity coordinates $\{q_\alpha, p_\alpha\}$ enter strictly through completed squares in Eq. (2). Shifting $q_\alpha \mapsto \tilde{q}_\alpha = q_\alpha + \mathcal{D}_\alpha(R,\mathbf{q})/\omega_\alpha$ has unit Jacobian, yielding
$$Z_{\mathrm{cav}}(R, \mathbf{q}) = \prod_{\alpha=1}^M \int_{-\infty}^{\infty} dp_\alpha\, d\tilde{q}_\alpha \, \exp\!\left[-\beta\left(\frac{p_\alpha^2}{2} + \frac{1}{2}\omega_\alpha^2 \tilde{q}_\alpha^2\right)\right] = \prod_{\alpha=1}^M \frac{2\pi}{\beta\omega_\alpha}, \tag{12}$$
which is strictly independent of $(R, \mathbf{q})$ (and likewise integration over spectator coordinates $\{q_n\}$ via $\tilde{q}_n = q_n - C_n R/\omega_n^2$ yields a factor independent of $R$). Hence $W_{\mathrm{cl}}^{\mathrm{cav}}(R) = -\beta^{-1}\ln Z(R) = V(R) + \mathrm{const}$ identically, generalizing Refs. [11, 12] to arbitrary $N$ and $M$. Conversely, omitting $H_{\mathrm{DSE}}$ leaves an uncompensated quadratic cross term $-\frac{1}{2}\sum_\alpha \mathcal{D}_\alpha^2$, producing a spurious, gauge-variant barrier shift $-\frac{1}{2}\mathcal{D}^2$ (verified symbolically in Part 1A of `verify_all.py`). $\blacksquare$

### Theorem 1B (Exact Quantum Matsubara TST Shift — Strictly Non-Resonant and $O(1/N)$)
*Above the instanton crossover temperature $T > T_c = \hbar\omega_b/(2\pi k_B)$ ($T_c = 229.0\;\mathrm{K}$ for $\omega_b = 1000\;\mathrm{cm}^{-1}$), the exact harmonic/Matsubara quantum TST free-energy barrier shift $\Delta\Delta F^\ddagger_{\mathrm{qTST}} = \Delta F^\ddagger_{\mathrm{qTST,cav}} - \Delta F^\ddagger_{\mathrm{qTST,free}}$ under single-mode direct VSC (fixed $\Omega_R^2 = \omega_c^2\sum_{i=1}^N \chi_i^2$, $\chi_R^2\omega_c^2 = \Omega_R^2/N$, $\Omega_{\mathrm{rest}}^2 = \frac{N-1}{N}\Omega_R^2$) is given exactly by the matrix determinant lemma:*
$$\beta\,\Delta\Delta F^\ddagger_{\mathrm{qTST}} = \sum_{m=1}^{\infty} \ln\frac{1 + \dfrac{(\Omega_R^2/N)\,\nu_m^2}{(\nu_m^2 - \omega_b^2)\,D_M(\nu_m)}}{1 + \dfrac{(\Omega_R^2/N)\,\nu_m^2}{(\nu_m^2 + \omega_{\mathrm{well}}^2)\,D_M(\nu_m)}}, \qquad D_M(\nu_m) \equiv \nu_m^2 + \omega_c^2 + \frac{\nu_m^2\,\Omega_{\mathrm{rest}}^2}{\nu_m^2 + \omega_0^2}, \tag{13}$$
*where $\nu_m = 2\pi m/(\beta\hbar)$ are the bosonic Matsubara frequencies ($\nu_1 = 1310.1\;\mathrm{cm}^{-1}$ at $T = 300\;\mathrm{K}$).*

**Proof.** Writing the $(N+1)$-dimensional mass-weighted Hessian as $K_{\mathrm{cav}} = \mathrm{diag}(\omega_{\mathrm{loc}}^2, \omega_0^2, \dots, \omega_0^2, 0) + \mathbf{v}\mathbf{v}^T$ with $\mathbf{v} = (\chi_R\omega_c, \chi_1\omega_c, \dots, \omega_c)^T$ and projecting onto the 3-dimensional subspace $(R, Q_B, q_c)$ (all $N-2$ dark spectator modes are identically decoupled from both $R$ and $q_c$), the matrix determinant lemma $\det(A + \mathbf{v}\mathbf{v}^T) = \det(A)(1 + \mathbf{v}^T A^{-1}\mathbf{v})$ applied to $A = \nu_m^2 I + K_{\mathrm{cav}}\big|_{\chi_R=0}$ yields Eq. (13) identically (verified symbolically in Part 1C and against direct $(N+1)\times(N+1)$ Hessian diagonalization to error $\le 2.9\times 10^{-12}$ in Part 2 of `verify_all.py`).

**Physical Consequences:**
1. **Strictly non-resonant:** Because every factor in Eq. (13) is evaluated along the imaginary frequency axis $i\nu_m$, $D_M(\nu_m)$ increases strictly monotonically with $\omega_c^2$. Consequently $\beta\Delta\Delta F^\ddagger_{\mathrm{qTST}}$ decreases smoothly and monotonically with $\omega_c$ with **zero resonance peak** at $\omega_c = \omega_0$ (Part 2: for $N=1, \Omega_R = 100\;\mathrm{cm}^{-1}$, $\beta\Delta\Delta F^\ddagger_{\mathrm{qTST}}$ decreases monotonically from $+1.098\times 10^{-2}$ at $400\;\mathrm{cm}^{-1}$ to $+6.806\times 10^{-3}$ at $1190\;\mathrm{cm}^{-1}$ and $+3.901\times 10^{-3}$ at $2000\;\mathrm{cm}^{-1}$).
2. **Strict $O(1/N)$ scaling:** At fixed $\Omega_R = 100\;\mathrm{cm}^{-1}$ and $\omega_c = 1189.7\;\mathrm{cm}^{-1}$, $N\cdot\beta\Delta\Delta F^\ddagger_{\mathrm{qTST}}$ converges immediately to $+6.823\times 10^{-3}$ (Table 1), giving $k_{\mathrm{qTST}}/k_{\mathrm{free}} = 0.999993$ at $N = 1024$ and $1 - O(10^{-11})$ for macroscopic $N \sim 10^9$.

| $N$ | $\beta\Delta\Delta F^\ddagger_{\mathrm{qTST}}$ (Schur) | $N\,\beta\Delta\Delta F^\ddagger_{\mathrm{qTST}}$ | $k_{\mathrm{qTST}}/k_{\mathrm{free}}$ | Full-matrix vs Schur error |
| ---: | ---: | ---: | ---: | ---: |
| 1 | $+6.8058\times 10^{-3}$ | $+6.8058\times 10^{-3}$ | 0.993217 | $4.1\times 10^{-15}$ |
| 4 | $+1.7047\times 10^{-3}$ | $+6.8188\times 10^{-3}$ | 0.998297 | $1.6\times 10^{-13}$ |
| 16 | $+4.2638\times 10^{-4}$ | $+6.8220\times 10^{-3}$ | 0.999574 | $9.4\times 10^{-13}$ |
| 64 | $+1.0661\times 10^{-4}$ | $+6.8229\times 10^{-3}$ | 0.999893 | $2.9\times 10^{-12}$ |
| 1024 | $+6.6632\times 10^{-6}$ | $+6.8231\times 10^{-3}$ | 0.999993 | (exact Schur) |

*Table 1: Exact quantum Matsubara TST barrier shift at $T = 300\;\mathrm{K}$, $\omega_b = 1000\;\mathrm{cm}^{-1}$, $\Omega_R = 100\;\mathrm{cm}^{-1}$, $\omega_c = \omega_0 = 1189.7\;\mathrm{cm}^{-1}$ (Part 2 of `verify_all.py`).*

---

## 3. Theorem 2: Exact Collective Schur-Complement Effective Bath and Overlap Factorization

Since static barrier energetics contribute identically zero (classical) or non-resonant $O(1/N)$ shifts (quantum), any resonant VSC rate modification must be **dynamical**. Because the $N_s$ surrounding harmonic molecular modes and cavity mode(s) enter Eq. (2) quadratically, we eliminate them **without approximation** in Laplace space ($d/dt \to z$) to obtain the exact Generalized Langevin Equation (GLE) for the single reacting coordinate $R(t)$:
$$\ddot{R}(t) + V'(R(t)) + \int_0^t \eta_{\mathrm{eff}}(t - s)\,\dot{R}(s)\,ds = \xi_{\mathrm{eff}}(t), \qquad J_{\mathrm{eff}}(\omega) = \omega\,\mathrm{Re}\,\hat{\eta}_{\mathrm{eff}}(-i\omega + 0^+). \tag{14}$$

### Theorem 2A (Exact Direct-Coupling Collective Effective Bath — Topology I-A)
*Define the total displaced cavity coordinate $Q_{\mathrm{tot}} \equiv q_c + \chi_R R + \sum_{j=1}^{N-1}\chi_j q_j$. Eliminating $q_c$ and all $N-1$ spectators with damping $\gamma_c, \gamma_v$ and arbitrary frequencies $\{\omega_j\}$ gives the exact cavity-induced Laplace friction kernel:*
$$\hat{\eta}_{\mathrm{cav}}^{\mathrm{dir}}(z) = \frac{\chi_R^2\,\omega_c^2\,(z + \gamma_c)}{z^2 + z\gamma_c + \omega_c^2 + (z^2 + z\gamma_c)\displaystyle\sum_{j=1}^{N-1}\frac{\chi_j^2\,\omega_c^2}{z^2 + z\gamma_v + \omega_j^2}}. \tag{15}$$

**Proof.** From Eq. (2), the Laplace-transformed equations of motion are $(z^2 + z\gamma_c) q_c = -\omega_c^2 Q_{\mathrm{tot}}$ and $(z^2 + z\gamma_v + \omega_j^2) q_j = -\chi_j\omega_c^2 Q_{\mathrm{tot}}$. Substituting both into $Q_{\mathrm{tot}} = q_c + \chi_R R + \sum_j \chi_j q_j$ gives
$$Q_{\mathrm{tot}} = \frac{\chi_R R}{1 + \dfrac{\omega_c^2}{z^2 + z\gamma_c} + \displaystyle\sum_{j=1}^{N-1}\frac{\chi_j^2\omega_c^2}{z^2 + z\gamma_v + \omega_j^2}}. \tag{16}$$
Evaluating the cavity+DSE force $F_R^{\mathrm{cav}} = -\chi_R\omega_c^2 Q_{\mathrm{tot}} \equiv -z\hat{\eta}_{\mathrm{cav}}^{\mathrm{dir}}(z)R$ yields Eq. (15) identically (verified symbolically in Part 1D of `verify_all.py`). Note that $\lim_{z\to 0}[z\hat{\eta}_{\mathrm{cav}}^{\mathrm{dir}}(z)] = 0$, confirming zero static potential shift. $\blacksquare$

**Key Consequences of Eq. (15):**
1. **Strict $O(1/N)$ amplitude:** At fixed collective Rabi splitting $\Omega_R^2 = \omega_c^2\sum_{i=1}^N \chi_i^2$, the numerator carries $\chi_R^2\omega_c^2 = \Omega_R^2 / N = O(1/N)$, while the spectator sum in the denominator approaches the $N$-independent collective self-energy $\Omega_R^2/(z^2 + z\gamma_v + \omega_0^2)$.
2. **Polariton stop-band at $\omega = \omega_0$:** On resonance ($\omega_c = \omega_0$), evaluating $J_{\mathrm{cav}}^{\mathrm{dir}}(\omega) = \omega\,\mathrm{Re}\,\hat{\eta}_{\mathrm{cav}}^{\mathrm{dir}}(-i\omega)$ shows that the $N=1$ Lorentzian peak at $\omega_0$ splits into two $O(1/N)$ polariton peaks at $\omega_\pm \approx \omega_0 \pm \Omega_R/2$ with a **destructive anti-resonance (stop-band)** at $\omega = \omega_0$ where $J_{\mathrm{cav}}^{\mathrm{dir}}(\omega_0) \approx \frac{\Omega_R^2}{N}\frac{\omega_0\gamma_v}{\gamma_c\gamma_v + \Omega_R^2} \le \omega_0\gamma_v/N$.
3. **Dynamical rate regimes (Verified in Parts 3 & 4 of `verify_all.py`):**
   - *High-friction spatial diffusion (Grote–Hynes [13, 25]):* Solving $\lambda_{\mathrm{GH}}^2 + \lambda_{\mathrm{GH}}[\gamma_0 + \hat{\eta}_{\mathrm{cav}}^{\mathrm{dir}}(\lambda_{\mathrm{GH}})] = \omega_b^2$ gives $\kappa_{\mathrm{GH}} = \lambda_{\mathrm{GH}}/\omega_b$. Direct $(N+1)$-body BAOAB Langevin Bennett–Chandler reactive-flux simulations ($12{,}000$ trajectories per $N$, $\Omega_R = 0.8\omega_b$, $\gamma_0 = 0.5\omega_b$) agree with exact Schur-complement Grote–Hynes to $0.5\text{--}1.9\%$ across $N = 1, 2, 4, 8, 16$, confirming $1 - \kappa_{\mathrm{GH}}/\kappa_{\mathrm{free}} = 0.149/N \to 0$ (Table 2).
   - *Low-friction classical energy diffusion (PGH [15, 26]):* Using the exact separatrix Fourier power $|\tilde{v}_{\mathrm{sep}}(\omega)|^2 = 8 E_b [\pi\omega/(\omega_b^2\cosh(\frac{\pi\omega}{2\omega_b}))]^2$ of the quartic well ($\gamma_0 = 0.02\omega_b$, $\Omega_R = 0.25\omega_b$, $\omega_c = \omega_{\mathrm{well}}$), single-molecule PGH enhancement $\kappa_{\mathrm{PGH}}/\kappa_{\mathrm{free}} = 1.670$ at $N=1$ collapses strictly as $1 + 1.256/N$ ($1.00123$ at $N = 1024$; $1.000077$ at $N = 16{,}384$; Part 3 of `verify_all.py`), confirming Ref. [15].
   - *Low-friction quantum vibrational doorway [16–19]:* Exact full-Hilbert-space Lindblad dynamics of the Colbert–Miller DVR double well ($E_b = 3400\;\mathrm{cm}^{-1}$, $\omega_{0\to 1} = 1283.8\;\mathrm{cm}^{-1}$, $\Delta_1 = 1.804\;\mathrm{cm}^{-1}$) produces a sharp $2.974\times$ resonant rate peak at $N = 1$ ($\omega_c = \omega_{0\to 1}$, $g_R = 1.5\;\mathrm{cm}^{-1}$; off-resonant control $1.007\times$), matching Schur-complement FGR ($2.880\times$). Adding just one resonant spectator with $\Omega_R = 60\;\mathrm{cm}^{-1}$ opens the polariton stop-band and immediately collapses the rate ratio from $2.974$ down to $1.058$ (FGR: $1.054$; Part 4A of `verify_all.py`).

### Theorem 2B (Cooperative Overlap Factorization Theorem — Topology I-B)
*In Topology I-B ($\chi_R = 0$, arbitrary solute–solvent couplings $\mathbf{C} = (C_1, \dots, C_N)$, arbitrary cavity couplings $\boldsymbol{\chi} = (\chi_1, \dots, \chi_N)$, degenerate spectator frequency $\omega_n = \omega_0$ with damping $\gamma_v$, and collective Rabi splitting $\Omega_R^2 = \omega_c^2\|\boldsymbol{\chi}\|^2$), the exact Schur-complement friction kernel seen by the reacting coordinate $R$ factorizes identically into bright (cavity-modified) and dark (cavity-free) channels:*
$$\hat{\eta}_{\mathrm{coop}}(z) = \alpha_{\mathrm{overlap}}\,\hat{\eta}_{\mathrm{bright}}(z; \omega_c, \Omega_R, \gamma_c, \gamma_v) + (1 - \alpha_{\mathrm{overlap}})\,\hat{\eta}_{\mathrm{dark}}(z; \gamma_v), \tag{17}$$
*where the geometric bright-to-local overlap fraction is*
$$\alpha_{\mathrm{overlap}} \equiv \frac{\left(\sum_{n=1}^N C_n \chi_n\right)^2}{\left(\sum_{n=1}^N C_n^2\right)\left(\sum_{n=1}^N \chi_n^2\right)} \in [0, 1], \tag{18}$$
*and the dark and bright channel kernels are*
$$\hat{\eta}_{\mathrm{dark}}(z) = \frac{\|\mathbf{C}\|^2(z + \gamma_v)}{\omega_0^2(z^2 + z\gamma_v + \omega_0^2)}, \quad \hat{\eta}_{\mathrm{bright}}(z) = \frac{\|\mathbf{C}\|^2}{\omega_0^2 z}\!\left[1 - \frac{\omega_0^2(z^2 + z\gamma_c + \omega_c^2)}{(z^2 + z\gamma_v + \omega_0^2)(z^2 + z\gamma_c + \omega_c^2) + (z^2 + z\gamma_c)\Omega_R^2}\right]. \tag{19}$$

**Proof.** From $(z^2 + z\gamma_v + \omega_0^2)q_n = C_n R - \chi_n\omega_c^2 Q_{\mathrm{tot}}$ and $(z^2 + z\gamma_c)q_c = -\omega_c^2 Q_{\mathrm{tot}}$ with $Q_{\mathrm{tot}} = q_c + \sum_n \chi_n q_n$, solving for $Q_{\mathrm{tot}}$ and evaluating $F_R^{\mathrm{coop}} = \sum_n C_n q_n - \|\mathbf{C}\|^2 R/\omega_0^2$ produces a rank-one cavity correction proportional to $(\sum_n C_n\chi_n)^2 = \alpha_{\mathrm{overlap}}\|\mathbf{C}\|^2\|\boldsymbol{\chi}\|^2$. Separating the $\alpha_{\mathrm{overlap}}$ and $(1 - \alpha_{\mathrm{overlap}})$ terms yields Eqs. (17)–(19) identically (verified symbolically in Part 1D of `verify_all.py`). In the general disordered case ($\omega_n$ distinct), the exact resolvent generalizes via $d_n(z) = z^2 + z\gamma_v + \omega_n^2$ to
$$-z\hat{\eta}_{\mathrm{coop}}(z) = \sum_{n=1}^N C_n^2\!\left(\frac{1}{d_n(z)} - \frac{1}{\omega_n^2}\right) - \frac{\omega_c^2\left(\sum_{n=1}^N \frac{C_n\chi_n}{d_n(z)}\right)^2}{1 + \frac{\omega_c^2}{z^2+z\gamma_c} + \omega_c^2\sum_{n=1}^N \frac{\chi_n^2}{d_n(z)}}. \tag{20}$$
$\blacksquare$

**Exact Scaling Corollary (Locality and Orientational Disorder):**
1. **Idealized infinite-range aligned limit ($\alpha_{\mathrm{overlap}} = 1$):** When $C_n \propto \chi_n$ across all $N$ molecules (as assumed in Refs. [3, 14, 20]), the dark modes decouple completely and $J_{\mathrm{eff}}(\omega) = J_{\mathrm{bright}}(\omega)$ splits into polariton peaks at $\omega_\pm$, yielding $O(1)$ resonant suppression ($k_{\mathrm{res}}/k_{\mathrm{free}} = 0.396$ at $\Omega_R = 60\;\mathrm{cm}^{-1}$, matching analytical FGR $0.405$; Table 2).
2. **Short-range solvation locality:** If the reacting solute couples only to $N_{\mathrm{loc}} = O(1)$ first-solvation-shell neighbors out of $N$ cavity molecules (even with perfect dipole alignment $\chi_n = \chi$), Cauchy–Schwarz gives $\alpha_{\mathrm{overlap}} \le N_{\mathrm{loc}}/N = O(1/N)$.
3. **Isotropic orientational disorder (Exact Finite-$N$ Theorem):** For *any* fixed deterministic coupling vector $\mathbf{C} \neq \mathbf{0}$ (even infinite-range!) and i.i.d. sign-symmetric cavity couplings $\chi_n = \chi_0 u(\mathbf{r}_n)\cos\varphi_n$ ($\mathbb{P}(\chi_n) = \mathbb{P}(-\chi_n)$), sign-flip invariance eliminates all off-diagonal terms $\mathbb{E}[\chi_m\chi_n/\|\boldsymbol{\chi}\|^2] = 0$ ($m\neq n$) and exchangeability forces $\mathbb{E}[\chi_n^2/\|\boldsymbol{\chi}\|^2] = 1/N$, hence
   $$\mathbb{E}[\alpha_{\mathrm{overlap}}] = \frac{1}{\|\mathbf{C}\|^2}\sum_{n=1}^N C_n^2 \cdot \frac{1}{N} = \frac{1}{N} \qquad \text{(exact for all finite } N \ge 1\text{!)}. \tag{21}$$
   Verified numerically in Part 1E ($N\cdot\mathbb{E}[\alpha_{\mathrm{overlap}}] = 1.010, 0.998, 0.996, 1.008$ at $N = 10, 50, 200, 1000$) and directly in both classical $(N+1)$-body Langevin MD (Part 3) and exact full-Hilbert-space quantum Lindblad dynamics (Part 4B, Table 2).

| System & Regime | Overlap $\alpha_{\mathrm{overlap}}$ | Exact Direct Simulation ($k_{\mathrm{cav}}/k_{\mathrm{free}}$) | Analytical Reduced Theory | Agreement |
| :--- | :---: | :---: | :---: | :---: |
| **Classical GH** (Direct $N=1, \Omega_R=0.8\omega_b$) | — | 0.8599 (MD, $\kappa=0.6648$) | 0.8468 (GH, $\kappa=0.6612$) | 0.5% on $\kappa$ |
| **Classical GH** (Direct $N=16, \Omega_R=0.8\omega_b$) | — | 1.0063 (MD, $\kappa=0.7779$) | 0.9907 (GH, $\kappa=0.7735$) | 0.6% on $\kappa$ |
| **Classical GH** (Coop $N=2$, Aligned) | $1.0$ | 0.9824 (MD, $\kappa=0.6885$) | 0.9698 (GH, $\kappa=0.6826$) | 0.9% on $\kappa$ |
| **Classical GH** (Coop $N=2$, Anti-aligned) | $0.0$ | 1.0045 (MD, $\kappa=0.7039$) | 1.0000 (GH, $\kappa=0.7039$) | 0.0% on $\kappa$ |
| **Quantum Doorway** (Direct $N=1$, res $\omega_c=\omega_{01}$) | — | 2.9735 (Full Lindblad) | 2.8802 (Schur FGR) | 3.1% |
| **Quantum Doorway** (Direct $N=2$, stop-band) | — | 1.0575 (Full Lindblad) | 1.0537 (Schur FGR) | 0.4% |
| **Quantum Doorway** (Coop $N=2$, Aligned) | $1.0$ | 0.3962 (Full Lindblad) | 0.4047 (Overlap FGR) | 2.1% |
| **Quantum Doorway** (Coop $N=2$, Local $N_{\mathrm{loc}}=1$) | $0.5$ | 0.7337 (Full Lindblad) | 0.7422 (Overlap FGR) | 1.2% |
| **Quantum Doorway** (Coop $N=2$, Anti-aligned) | $0.0$ | 0.9956 (Full Lindblad) | 1.0000 (Overlap FGR) | 0.4% |

*Table 2: Direct check of reduced Schur-complement Grote–Hynes and Overlap-FGR theories against first-principles $(N+1)$-body Langevin Bennett–Chandler MD (Part 3) and exact full-Hilbert-space quantum Lindblad dynamics (Part 4 of `verify_all.py`).*

**Purely Kinetic Eyring Temperature Dependence (Part 4D of `verify_all.py`):** Fitting $\ln(k/T) = -\Delta H^\ddagger/(RT) + \Delta S^\ddagger/R$ over $T \in [260, 340]\;\mathrm{K}$ for the $E_b = 3400\;\mathrm{cm}^{-1}$ double well ($\alpha_{\mathrm{overlap}} = 1$, $\Omega_R = 60\;\mathrm{cm}^{-1}$) yields an apparent shift from $\Delta H^\ddagger = 10.234\;\mathrm{kJ\,mol^{-1}}$ (cavity-free; FGR: $10.252$) to $6.722\;\mathrm{kJ\,mol^{-1}}$ (resonant VSC; FGR: $6.764$) and $\Delta\Delta S^\ddagger = -19.27\;\mathrm{J\,mol^{-1}\,K^{-1}}$, arising **purely** from kinetic competition between the VSC-suppressed thermally activated doorway channel and the uncoupled tunneling/background channel (zero static barrier change). Under realistic locality/disorder ($\alpha_{\mathrm{overlap}} = O(1/N)$), these apparent Eyring shifts likewise vanish as $O(1/N)$.

---

## 4. Theorem 3: Full 3D Multimode Planar Fabry–Pérot Electrodynamics

To eliminate any artifact of the single-mode approximation (where $1/N \propto 1/(\rho A L)$ depends artificially on the arbitrary quantization area $A$), we treat the full 3D continuum of transverse wavevectors $\mathbf{k}_\parallel$, longitudinal orders $m_z$, and TE ($s$) / TM ($p$) polarizations of a planar Fabry–Pérot cavity of mirror spacing $L$, lateral area $A \to \infty$, mirror reflection amplitudes $r_s, r_p$ ($|r| = \exp(-\pi/(2Q))$), and background refractive index $n_c$, filled with an isotropic liquid of molecular density $\rho$ whose collective IR transition ($\omega_0$, linewidth $\gamma_v$, collective Rabi splitting $\Omega_R$) generates the macroscopic dispersive permittivity:
$$\varepsilon(\omega) = n_c^2 \varepsilon_0\,\varepsilon_r(\omega), \qquad \varepsilon_r(\omega) = 1 + \frac{\Omega_R^2}{\omega_0^2 - \omega^2 - i\omega\gamma_v}, \qquad \Omega_R^2 = \frac{2\rho\,\omega_0\,\mu_{01}^2}{3\varepsilon_0 n_c^2 \hbar}. \tag{22}$$
(At $k = n_c\omega_0/c$, the polariton dispersion $c^2 k^2/\omega^2 = n_c^2\varepsilon_r(\omega)$ yields $\omega_+ - \omega_- = \Omega_R$ identically, matching Eq. (6).)

### Theorem 3 (Exact 3D Fabry–Pérot Intensive $1/N_{\mathrm{eff}}$ Bound)
*For a tagged reacting molecule at axial position $z_0 \in (0, L)$ inside the planar Fabry–Pérot cavity, the exact electromagnetic bath modification relative to the matched cavity-free bulk liquid at the same density $\rho$ ($L \to \infty$) is completely independent of the lateral area $A$ and is governed by the exact Sommerfeld dyadic Green's-function difference $\Delta\Gamma_{\mathrm{FP}}(z_0, \omega) = \Delta F_P(z_0, \omega; L, \Omega_R, Q)\,\Gamma_0(\omega)$:*
$$\Delta F_{P,\parallel}(z_0, \omega) = \frac{3}{4}\,\mathrm{Re}\!\int_0^\infty \frac{u\,du}{s(u)}\!\left[\frac{r_s(e^{2ik_0 L s \zeta} + e^{2ik_0 L s(1-\zeta)}) + 2r_s^2 e^{2ik_0 L s}}{1 - r_s^2 e^{2ik_0 L s}} + \frac{s^2}{\varepsilon_r}\,\frac{-r_p(e^{2ik_0 L s \zeta} + e^{2ik_0 L s(1-\zeta)}) + 2r_p^2 e^{2ik_0 L s}}{1 - r_p^2 e^{2ik_0 L s}}\right], \tag{23}$$
$$\Delta F_{P,\perp}(z_0, \omega) = \frac{3}{2}\,\mathrm{Re}\!\int_0^\infty \frac{u^3\,du}{\varepsilon_r\,s(u)}\,\frac{r_p(e^{2ik_0 L s \zeta} + e^{2ik_0 L s(1-\zeta)}) + 2r_p^2 e^{2ik_0 L s}}{1 - r_p^2 e^{2ik_0 L s}}, \tag{24}$$
*where $k_0 = n_c\omega/c$, $\zeta = z_0/L$, $s(u) = \sqrt{\varepsilon_r(\omega) - u^2}$ ($\mathrm{Im}\,s \ge 0$), and the bulk-medium free-space radiative rate satisfies the exact intensive identity*
$$\Gamma_0(\omega_0) = \frac{n_c\,\omega_0^3\,\mu_{01}^2}{3\pi\varepsilon_0\hbar c^3} = \frac{2\pi}{N_{\mathrm{eff}}}\,\frac{\Omega_R^2}{\omega_0}, \qquad N_{\mathrm{eff}} \equiv \rho\!\left(\frac{\lambda_0}{n_c}\right)^3. \tag{25}$$

**Proof & Numerical Verification (Part 5 of `verify_all.py`):**
1. Eliminating $\mu_{01}^2 = 3\varepsilon_0 n_c^2 \hbar \Omega_R^2 / (2\rho\omega_0)$ from Eq. (22) inside the Fermi–Dirac / Weisskopf–Wigner radiative rate $\Gamma_0(\omega_0) = n_c\omega_0^3\mu_{01}^2/(3\pi\varepsilon_0\hbar c^3)$ and using $\omega_0/c = 2\pi/\lambda_0$ gives $\Gamma_0(\omega_0) = \frac{n_c^3\omega_0^2\Omega_R^2}{2\pi\rho c^3} = \frac{2\pi}{\rho(\lambda_0/n_c)^3}\frac{\Omega_R^2}{\omega_0}$ identically.
2. Deforming the integration contour to $u(t) = t - i\alpha t/(1+t^2)$ ($\alpha = 0.15$) keeps $\mathrm{Im}\,s(u) > 0$ along the entire path, avoiding all guided-mode poles and branch points. In the near-PEC empty-cavity limit ($r_s = -0.9999, r_p = +0.9999, \varepsilon_r = 1$), Eqs. (23)–(24) match the exact analytical parallel-plate formulas $\Gamma_\parallel^{\mathrm{PEC}}/\Gamma_0 = \frac{3\pi}{2 k_0 L}\sum_{m=1}^{\lfloor k_0 L/\pi\rfloor}(1 + \frac{m^2\pi^2}{k_0^2 L^2})\sin^2(m\pi\zeta)$ and $\Gamma_\perp^{\mathrm{PEC}}/\Gamma_0 = \frac{3\pi}{2k_0 L} + \frac{3\pi}{k_0 L}\sum_{m=1}^{\lfloor k_0 L/\pi\rfloor}(1 - \frac{m^2\pi^2}{k_0^2 L^2})\cos^2(m\pi\zeta)$ to $< 5\times 10^{-4}$ (Part 5A).

**Physical Consequences for Detuning, Density, Geometry, and Magnitude (Parts 5B–5D):**
1. **Normal-incidence cutoff & bounded planar Purcell factor:** At $m_z = 1$ ($k_0 L = \pi$, $\omega_c(k_\parallel=0) = \omega_0$), integrating over the 2D continuum of oblique modes $\mathbf{k}_\parallel$ integrates out the single-mode $Q$-factor resonance into a **bounded step discontinuity** at normal incidence with universal upper bound $F_{P,\parallel}^{\max} = 3$ (independent of $Q$!).
2. **Collective optical-thickness damping:** At realistic IR VSC parameters ($\tilde{\nu}_0 = 1000\;\mathrm{cm}^{-1}$, $\lambda_0 = 10\;\mu\mathrm{m}$, $n_c = 1.4$, $\rho = 5\;\mathrm{M} \implies N_{\mathrm{eff}} = 1.097\times 10^{12}$, $Q = 80$, $\gamma_v = 10\;\mathrm{cm}^{-1}$), turning on collective VSC ($\Omega_R = 20 \to 80 \to 120\;\mathrm{cm}^{-1}$) makes the molecular slab optically thick at $\omega_0$ ($\mathrm{Im}\,\varepsilon_r(\omega_0) = \Omega_R^2/(\omega_0\gamma_v) = 0.04 \to 0.64 \to 1.44$), which **attenuates** round-trip mirror interference $e^{2ik_0 L s}$ and **reduces** the resonant-minus-off-resonant Purcell contrast $|\Delta F_{P,\parallel}(\mathrm{res}) - \Delta F_{P,\parallel}(\mathrm{off})|$ from $2.36$ ($\Omega_R=0$) down to $0.345$ ($\Omega_R = 80\;\mathrm{cm}^{-1}$) and $0.062$ ($\Omega_R = 120\;\mathrm{cm}^{-1}$)!
3. **Spatial profile & cavity order $m_z$:** At $\Omega_R = 20\;\mathrm{cm}^{-1}$, $\Delta F_{P,\parallel}(z_0)$ varies symmetrically across the cavity axis from $-1.028$ ($z_0/L = 0.1, 0.9$) to $+0.738$ ($z_0/L = 0.5$), and oscillates with cavity order $m_z$ between antinodes ($m_z = 1: +0.738$; $m_z = 3: +0.157$) and nodes ($m_z = 2: -0.068$), directly reflecting the local mode-profile sensitivity emphasized in Ref. [1].
4. **Macroscopic Fabry–Pérot vs Sub-Wavelength Nanocavity Bound:** Across $\Omega_R \in [20, 120]\;\mathrm{cm}^{-1}$, the fractional local bath modification $|\Delta\Gamma_{\mathrm{FP}}|/\gamma_v$ peaks at just **$1.26\times 10^{-12}$** (and universally obeys $|\Delta k_{\mathrm{FP}}/k_{\mathrm{bulk}}| \le 3\Gamma_0(\omega_0)/\gamma_v \sim 10^{-11}$). Conversely, confining the same molecular transition to a sub-wavelength plasmonic/nanophotonic cavity ($Q = 20$, $V_{\mathrm{eff}} = 30\;\mathrm{nm}^3 \implies N_{\mathrm{in}\,V} = 90$, $F_P = 1.85\times 10^{10}$) raises $\Gamma_{\mathrm{cav}}/\gamma_v$ to $6.8\times 10^{-2}$ (reaching $O(1)$ for $V_{\mathrm{eff}} \lesssim 10\;\mathrm{nm}^3$ or higher $Q$).

---

## 5. Theorem 4: Exact Non-Secular Resolution of Collective London-Dispersion Catalysis [2]

Ref. [2] demonstrated that for $N = 2$ molecules strongly coupled to a cavity mode, vibrationally-resolved London dispersion produces sharp resonant rate enhancement across **all** solvent friction regimes, and observed that the thermally weighted eigenstate-diagonal variance $\mathrm{Var}_{\mathrm{eig}}(\hat{C}_6) = \sum_j p_j(\langle j|\hat{C}_6|j\rangle - \langle\hat{C}_6\rangle)^2$ drops below the cavity-free value and flattens out up to $N = 26$. Because state crossings in higher excitation manifolds invalidate the secular Pauli master equation, Ref. [2] left the collective $N \to \infty$ rate behavior open. We now solve the exact non-secular Lindblad master equation (8) for **arbitrary $N$** without the secular approximation or excitation-manifold truncation.

### Theorem 4A (Diagonal-vs-Coherence Variance Conservation & Dark-State Semilocalization)
*For any local Hermitian observable $\hat{O}_{AB}$ (in particular the slow excitation-number-conserving dispersion envelope $\hat{C}_6^{(0)} = \sum_n \hat{P}_n \hat{C}_6 \hat{P}_n$) acting solely on molecules $A$ and $B$, the exact quantum thermal variance decomposes identically into secular (eigenstate-diagonal) and off-diagonal coherence parts:*
$$\underbrace{\mathrm{Tr}\!\left(\hat{\rho}_\beta (\hat{C}_6^{(0)})^2\right) - \langle\hat{C}_6^{(0)}\rangle^2}_{\mathrm{Var}_{\mathrm{true}}(\hat{C}_6^{(0)})} = \underbrace{\sum_j p_j \big(\langle j|\hat{C}_6^{(0)}|j\rangle - \langle\hat{C}_6^{(0)}\rangle\big)^2}_{\mathrm{Var}_{\mathrm{eig}}(\hat{C}_6)\;\text{(Ref. [2] Fig. 8)}} + \underbrace{\sum_{j\neq k} p_j \big|\langle j|\hat{C}_6^{(0)}|k\rangle\big|^2}_{\mathrm{Var}_{\mathrm{coh}}(\hat{C}_6^{(0)})}. \tag{26}$$
*Under collective coupling ($g_i \propto \Omega_R/\sqrt{N}$) with frequency disorder $\sigma$:*
1. *Dark-state semilocalization [22, 23] keeps the local inverse participation ratio $\mathrm{IPR}_A = \sum_q |U_{Aq}|^4 < 1$ strictly $O(1)$ as $N \to \infty$ (because the cavity-mediated pairwise coupling $\sim g_i g_j/\Omega_R = O(\Omega_R/N)$ matches the disordered level spacing $\delta\omega \sim \sigma/N$), forcing $\mathrm{Var}_{\mathrm{eig}}(\hat{C}_6)$ to plateau at an $O(1)$-suppressed value ($\approx 0.25\times\mathrm{Var}_{\mathrm{eig,free}}$) even at $N = 1024$.*
2. *Because $\hat{C}_6^{(0)}$ acts only on $(A, B)$, $\mathrm{Var}_{\mathrm{true}}(\hat{C}_6^{(0)})$ depends exclusively on the 2-mode Gaussian reduced density matrix $\hat{\rho}_{AB} = \mathrm{Tr}_{\mathrm{cav},3\dots N}(\hat{\rho}_\beta)$, whose covariance elements $N_{ab} = \sum_q U_{aq} U_{bq}\bar{n}(\omega_q)$ ($a,b\in\{A,B\}$) shift strictly at $O(g_c^2) = O(1/N)$. Consequently,*
$$\frac{\mathrm{Var}_{\mathrm{true}}^{\mathrm{res}}(\hat{C}_6^{(0)})}{\mathrm{Var}_{\mathrm{true}}^{\mathrm{free}}(\hat{C}_6^{(0)})} = 1 + O\!\left(\frac{1}{N}\right) \xrightarrow{N\to\infty} 1. \tag{27}$$
*Thus 100% of the $O(1)$ suppression in $\mathrm{Var}_{\mathrm{eig}}(\hat{C}_6)$ is transferred into off-diagonal coherences $\mathrm{Var}_{\mathrm{coh}}(\hat{C}_6^{(0)})$ between near-degenerate dark states separated by $\Delta E_{jk} \sim \sigma/N \ll \gamma_v$.*

**Exact Verification (Parts 6A & 6C of `verify_all.py`):** Exact quadrature and normal-ordered polynomial expansion reproduce $C_6(|0,0\rangle) = 1.6549$, $C_6(|1,0\rangle) = 2.3521$, $C_6(|D\rangle) = 1.2867$, and $C_6(|\mathrm{LP/UP}\rangle) = 2.5362$ (matching Ref. [2] to all printed digits). Evaluating exact all-excitation-manifold cumulants for $\mathrm{Var}_{\mathrm{eig}}(\hat{C}_6)$ and exact 2-mode Gaussian reduction for $\mathrm{Var}_{\mathrm{true}}(\hat{C}_6^{(0)})$ (averaged over 10 disorder realizations per $N$ with $g_c = 20\sqrt{2/N}\;\mathrm{cm}^{-1}$) yields Table 3:

| $N$ | $\mathrm{IPR}_A$ | $\mathrm{Var}_{\mathrm{eig}}(\mathrm{res})/\mathrm{Var}_{\mathrm{eig}}(\mathrm{free})$ | $\mathrm{Var}_{\mathrm{true}}(\mathrm{res})/\mathrm{Var}_{\mathrm{true}}(\mathrm{free})$ | $N\cdot[\mathrm{Var}_{\mathrm{true}}(\mathrm{res})/\mathrm{Var}_{\mathrm{true}}(\mathrm{free}) - 1]$ |
| ---: | :---: | :---: | :---: | :---: |
| 2 | 0.380 | 1.6591 | 1.012149 | 0.02430 |
| 8 | 0.231 | 0.7584 | 1.003029 | 0.02423 |
| 26 | 0.177 | 0.2976 | 1.000931 | 0.02422 |
| 64 | 0.219 | 0.2218 | 1.000378 | 0.02422 |
| 256 | 0.236 | 0.2557 | 1.000095 | 0.02421 |
| 1024 | 0.282 | 0.2570 | 1.000024 | 0.02421 |

*Table 3: Exact all-manifolds proof of Diagonal-vs-Coherence Variance Conservation in Benchmark Model II (Part 6C of `verify_all.py`). $\mathrm{Var}_{\mathrm{eig}}$ reproduces and extends Fig. 8 of Ref. [2] to $N = 1024$, while $\mathrm{Var}_{\mathrm{true}}$ obeys $1 + 0.02421/N$ to four significant figures.*

### Theorem 4B (Exact Non-Secular Dynamics, Crossover Scale $N_\star$, and $O(N_\star/N)$ Rate Collapse)
*Because Eq. (8) is quadratic in $(\hat{a}_i, \hat{a}_i^\dagger)$ with linear Lindblad jump operators, the exact steady state is Gaussian with covariance $N_{ij} = \langle \hat{a}_i^\dagger\hat{a}_j\rangle_{\mathrm{ss}}$ obeying the $(N+1)\times(N+1)$ Lyapunov equation*
$$A^* N + N A + D = 0, \qquad A = -i H_{\mathrm{LD}} - \tfrac{1}{2}\mathrm{diag}(\gamma_0, \dots, \gamma_N), \qquad D = \mathrm{diag}(\gamma_0\bar{n}_0, \dots, \gamma_N\bar{n}_N), \tag{28}$$
*and every two-time correlation function obeys the exact Quantum Regression Theorem and Wick's theorem:*
$$K_{C_6}(t) = \big\langle \delta\hat{C}_6(t)\,\delta\hat{C}_6(0)\big\rangle_{\mathrm{ss}} \quad \text{evaluated exactly via 4D complex-symmetric Gauss–Hermite quadrature.} \tag{29}$$
*Eliminating the cavity and the $N-2$ spectators yields the exact non-secular $2\times 2$ self-energy on $(A, B)$:*
$$\mathbf{\Sigma}_{AB}(\omega) = \frac{1}{\omega - \omega_c + i\frac{\kappa}{2} - \displaystyle\sum_{j=3}^N \frac{g_j^2}{\omega - \omega_j + i\frac{\gamma_v}{2}}} \begin{pmatrix} g_A^2 & g_A g_B \\ g_A g_B & g_B^2 \end{pmatrix}. \tag{30}$$
*Consequently, the cavity-enhanced local vibrational relaxation rate of molecule $A$, $\Delta\gamma_A = -2\,\mathrm{Im}\,\Sigma_{AA}(\omega_A)$, obeys*
$$\frac{\Delta\gamma_A(N)}{\gamma_v} \xrightarrow{N\gg 1} \frac{N_\star}{N}, \qquad N_\star \equiv \frac{g_A^2}{\overline{g^2}} \frac{\Omega_R^2 / (2\gamma_v)}{\kappa/2 + \mathrm{Im}[-\Pi_{\mathrm{cav}}(\omega_A)]} \approx \frac{g_A^2}{\overline{g^2}}\frac{\sqrt{2/\pi}\,\sigma}{\gamma_v} \quad \left(\frac{\Omega_R^2}{\sigma} \gg \kappa\right). \tag{31}$$

**Exact Verification & Fluctuating-Barrier Reaction Rate (Parts 6B, 6D, 6E of `verify_all.py`):**
1. **Cross-check against direct full-Fock-space Lindblad Liouvillian (Part 6B):** For $N = 2$ ($g_c = 20\;\mathrm{cm}^{-1}$, $n_{\mathrm{cut}} = 4 \implies 35$ Fock states, $1225\times 1225$ Liouvillian $\mathcal{L}$), the exact 4D Gauss–Hermite Wick correlator $K_{C_6}(t)$ reproduces both real and imaginary parts of $\mathrm{Tr}[\delta\hat{C}_6 e^{\mathcal{L}t}(\delta\hat{C}_6\hat{\rho}_{\mathrm{ss}})]$ to $7.7\times 10^{-4}$–$1.2\times 10^{-2}$ (limited solely by the $n_{\mathrm{cut}} = 4$ Fock cutoff of $x^8$).
2. **Reproduction of $N = 2$ resonant enhancement across all solvent frictions (Part 6D):** Coupling the 4-state switching matrix of Eq. (8) to exact Kramers–PGH escape rates on the asymmetric double well (10) reproduces sharp resonant rate enhancement at $N = 2$ ($g_c = 5\;\mathrm{cm}^{-1}$) across **all** friction regimes:
   - Low friction ($\xi = 5.6\times 10^{-5}\;\mathrm{a.u.}$): $k_{\mathrm{res}}/k_{\mathrm{free}} = 1.445$, $k_{\mathrm{off}}/k_{\mathrm{free}} = 1.006$, $k_{\mathrm{res}}(4Q)/k_{\mathrm{free}} = 1.270$;
   - Turnover ($\xi = 5.6\times 10^{-4}\;\mathrm{a.u.}$): $k_{\mathrm{res}}/k_{\mathrm{free}} = 1.495$, $k_{\mathrm{off}}/k_{\mathrm{free}} = 1.006$, $k_{\mathrm{res}}(4Q)/k_{\mathrm{free}} = 1.222$;
   - High friction ($\xi = 5.6\times 10^{-3}\;\mathrm{a.u.}$): $k_{\mathrm{res}}/k_{\mathrm{free}} = 1.422$, $k_{\mathrm{off}}/k_{\mathrm{free}} = 1.006$, $k_{\mathrm{res}}(4Q)/k_{\mathrm{free}} = 1.281$.
   Physically, because $\gamma_v \approx (50\;\mathrm{ps})^{-1}$ is slower than barrier escape on the lowered excited surface ($k_1 \gg k_0$), the cavity lifts the resonant-activation switching bottleneck via $k_{\mathrm{eff}}(\gamma) \approx k_0 + p_1 k_1 \gamma / (\gamma + k_1)$ [27].
3. **Collective $N$-scaling up to $N = 65{,}536$ at strictly fixed $\Omega_R = 25.0\;\mathrm{cm}^{-1}$ (Part 6E):** Because $\sigma/\gamma_v = 5.0/0.09858 = 50.7$ and $(A, B)$ sit at antinodes ($g_A^2/\overline{g^2} \approx 5.2$), Eq. (31) predicts $N_\star \approx 350$. Exact non-secular computation yields:

| $N$ | $\Delta\gamma_A/\gamma_v$ | $N\cdot(\Delta\gamma_A/\gamma_v)$ | $k_{\mathrm{res}}/k_{\mathrm{free}}$ | $k_{\mathrm{off}}/k_{\mathrm{free}}$ |
| ---: | ---: | ---: | :---: | :---: |
| 2 | $2.298\times 10^{1}$ | 46.0 | 1.4059 | 1.0351 |
| 32 | $2.141\times 10^{0}$ | 68.5 | 1.1640 | 1.0878 |
| 512 | $6.438\times 10^{-1}$ | 329.6 | 1.0693 | 1.0074 |
| 2048 | $1.424\times 10^{-1}$ | 291.7 | 1.0108 | 1.0018 |
| 8192 | $4.102\times 10^{-2}$ | 336.0 | 1.0030 | 1.0006 |
| 65536 | $5.816\times 10^{-3}$ | 381.2 | 1.0004 | 1.0001 |

*Table 4: Exact non-secular collective scaling of Benchmark Model II at strictly fixed $\Omega_R = 25.0\;\mathrm{cm}^{-1}$, $\xi = 5.6\times 10^{-4}\;\mathrm{a.u.}$, $T = 300\;\mathrm{K}$ (Part 6E of `verify_all.py`).*

This resolves the open question of Ref. [2]: moderate ensembles ($N \lesssim N_\star \approx 350$) retain genuine non-secular resonant enhancement, but in the experimentally relevant collective Fabry–Pérot limit ($N \sim 10^6\text{--}10^{12} \gg N_\star$), both $\Delta\gamma_A/\gamma_v$ and the per-reactant rate modification strictly collapse as $O(N_\star/N) \to 0$.

---

## 6. Decomposition of Local Contributors and Comparison Against Control Data

### 6.1 Complete Decomposition of Local Energetic and Dynamical Contributions

| Local Mechanism | Sharp Resonance at $\omega_c = \omega_0$? | Active Friction Regime | Single-Mode Scaling (fixed $\Omega_R$) | 3D Fabry–Pérot Scaling (fixed $\rho$) | Macroscopic IR Fabry–Pérot Magnitude |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Static classical barrier ($\Delta\Delta F^\ddagger_{\mathrm{cl}}$) | No ($\equiv 0$) | All | $\equiv 0$ | $\equiv 0$ | $0$ (exact) |
| Static quantum TST ($\Delta\Delta F^\ddagger_{\mathrm{qTST}}$) | No (monotonic) | All | $O(1/N)$ | $O(1/N_{\mathrm{eff}})$ | $\lesssim 10^{-10}$ |
| Barrier recrossing ($\kappa_{\mathrm{GH}}$, Direct) | No ($\omega_c \approx \omega_b$) | Moderate–High | $O(1/N)$ | $O(1/N_{\mathrm{eff}})$ | $\lesssim 10^{-11}$ |
| Classical energy diffusion ($\kappa_{\mathrm{PGH}}$, Direct) | Broad ($\omega_c \approx \omega_{\mathrm{well}}$) | Low | $O(1/N)$ | $O(1/N_{\mathrm{eff}})$ | $\lesssim 10^{-11}$ |
| Quantum doorway activation (Direct) | **Yes** ($\omega_c = \omega_{0\to 1}$) | Low | $O(1/N)$ + stop-band | $\le 3\Gamma_0/\gamma_v$ | $\sim 10^{-12}\text{--}10^{-11}$ |
| Cooperative spectator coupling ($\alpha_{\mathrm{overlap}}$) | **Yes** ($\omega_c = \omega_0$) | Low | $O(\alpha_{\mathrm{overlap}}) = O(1/N)$ | $O(N_{\mathrm{loc}}/N_{\mathrm{eff}})$ | $\sim 10^{-11}$ (isotropic); $O(1)$ only if $\alpha_{\mathrm{overlap}} = O(1)$ |
| Collective London dispersion ($K_{C_6}(t)$) | **Yes** ($\omega_c = \omega_g$) | **All** | $O(N_\star/N)$ ($N \gg N_\star$) | $O(N_\star/N_{\mathrm{eff}})$ | $\sim 10^{-9}\text{--}10^{-7}$ |

### 6.2 Quantitative Check Against Experimental and Control Data

Evaluating the exact 3D Fabry–Pérot bound $|\Delta k/k_{\mathrm{ctrl}}|_{\mathrm{FP}} \le 3\Gamma_0(\omega_0)/\gamma_v = \frac{6\pi}{N_{\mathrm{eff}}}\frac{\Omega_R^2}{\omega_0\gamma_v}$ against benchmark ground-state VSC reactions ($T = 300\;\mathrm{K}$, $n_c = 1.4$, $\gamma_v = 15\;\mathrm{cm}^{-1}$, Part 7 of `verify_all.py`):

| Experimental Benchmark | $\tilde{\nu}_0$ ($\mathrm{cm}^{-1}$) | $\Omega_R$ ($\mathrm{cm}^{-1}$) | $N_{\mathrm{eff}} = \rho(\lambda_0/n_c)^3$ | 3D Fabry–Pérot Bound | Reported $k_{\mathrm{cav}}/k_{\mathrm{ctrl}}$ | Null Control Replications | Equivalent $\Delta T$ |
| :--- | ---: | ---: | :---: | :---: | :---: | :---: | :---: |
| PTA desilylation [4, 6] | 860 | 98 | $1.04\times 10^{12}$ | $1.36\times 10^{-11}$ | $\sim 0.18\text{--}0.25$ | — | $-20.1\;\mathrm{K}$ |
| PNPA cooperative solvolysis [7, 10] | 1750 | 80 | $2.05\times 10^{11}$ | $2.24\times 10^{-11}$ | $\sim 10$ [7] | $1.00$ [10] | $+31.3\;\mathrm{K}$ |
| Phenyl isocyanate alcoholysis [8] | 2260 | 65 | $9.51\times 10^{10}$ | $2.47\times 10^{-11}$ | $\sim 0.20$ | — | $-24.1\;\mathrm{K}$ |
| Cyanate hydrolysis replication [9] | $\sim 3400$ | $\sim 400$ | $\sim 10^{11}$ | $\sim 10^{-10}$ | — | $1.00$ [9] | $0\;\mathrm{K}$ |

**Conclusions & Falsifiable Boundaries:**
1. **Agreement with stringent null control replications:** The first-principles equilibrium prediction $k_{\mathrm{cav}}/k_{\mathrm{off}} = 1 + O(10^{-11})$ agrees quantitatively with the null replications of Imperatore, Asbury, and Giebink [9] and Wiesehan and Xiong [10], which observed no detuning-dependent rate change under matched thermal and optical controls.
2. **Inability to account for macroscopic $O(1)$ shifts within equilibrium isotropic Pauli–Fierz QED:** Across all static energetic, dynamical recrossing, quantum doorway, multimode Fabry–Pérot, and non-secular London-dispersion channels, equilibrium collective VSC falls short of reported $O(1)$ macroscopic Fabry–Pérot rate changes [4–8] by **9 to 11 orders of magnitude**.
3. **Exact microscopic conditions required for a genuine $O(1)$ local rate change:** Our theorems pinpoint the exact assumptions whose violation is mathematically *necessary* for an $O(1)$ per-reactant rate change:
   - **Sub-wavelength mode confinement ($N_{\mathrm{eff}} \lesssim 10^2$):** Plasmonic/nanophotonic cavities with $V_{\mathrm{eff}} \sim 10\text{--}30\;\mathrm{nm}^3$ achieve $O(1)$ resonant rate modification via both quantum doorway activation and London-dispersion switching.
   - **Macroscopic spatial and orientational solvation coherence ($\alpha_{\mathrm{overlap}} = O(1)$):** Anisotropic/ordered domains (e.g., liquid crystals, self-assembled aggregates, or polarized interfacial layers) spanning a macroscopic fraction of the mode volume with non-zero net alignment $\overline{\cos\varphi} \neq 0$ bypass the $1/N$ dark-state dilution of Theorem 2B.
   - **Non-equilibrium radiation/thermal conditions or beyond-Gaussian correlated phases:** Breaking detailed balance ($T_{\mathrm{cav}} \neq T_{\mathrm{mol}}$ or ambient IR-probe excitation [1, 17]), optical/spectroscopic extraction artifacts [2], or non-perturbative collective electronic spin-glass/phase-transition correlations beyond harmonic/second-order dispersion theory [1, 24] remain the only viable physical mechanisms if macroscopic $O(1)$ shifts in isotropic Fabry–Pérot cavities are confirmed.

---

## 7. Independent Reproducibility

All symbolic proofs and numerical checks in this report are independently executed by `verify_all.py` (deterministic random seeds, strict warning enforcement via `python3 -W error -B verify_all.py`, runtime $\approx 22\;\mathrm{s}$, verbatim stdout recorded in `verification_output.txt`).

---

## References (All Directly Opened and Verified)

1. D. Sidler, C. M. Bustamante, F. P. Bonafé, M. Ruggenthaler, M. Sukharev, and A. Rubio, *Density-Functional Tight Binding Meets Maxwell: Unraveling the Mysteries of (Strong) Light-Matter Coupling Efficiently*, arXiv:2509.10111 (2025).
2. M. R. Fiechter and J. O. Richardson, *Resonant and collective modification of London dispersion interactions under vibrational strong coupling*, arXiv:2606.31932 (2026) (main text and Supplemental Material).
3. W. Ying, M. E. Mondal, E. R. Koessler, S. M. Vega, and P. Huo, *Collective Effects in Polariton Chemistry and Photophysics*, ChemRxiv, DOI:10.26434/chemrxiv-2025-x1smr (2025).
4. A. Thomas, J. George, A. Shalabney, M. Dryzhakov, S. J. Varma, J. Moran, T. Chervy, X. Zhong, E. Devaux, C. Genet, J. A. Hutchison, and T. W. Ebbesen, *Ground-State Chemical Reactivity under Vibrational Coupling to the Vacuum Electromagnetic Field*, Angew. Chem. Int. Ed. **55**, 11462–11466 (2016), DOI:10.1002/anie.201605504.
5. A. Thomas, L. Lethuillier-Karl, K. Nagarajan, R. M. A. Vergauwe, J. George, T. Chervy, A. Shalabney, E. Devaux, C. Genet, J. Moran, and T. W. Ebbesen, *Tilting a ground-state reactivity landscape by vibrational strong coupling*, Science **363**, 615–619 (2019), DOI:10.1126/science.aau7742.
6. A. Thomas, A. Jayachandran, L. Lethuillier-Karl, R. M. A. Vergauwe, K. Nagarajan, E. Devaux, C. Genet, J. Moran, and T. W. Ebbesen, *Ground state chemistry under vibrational strong coupling: dependence of thermodynamic parameters on the Rabi splitting energy*, Nanophotonics **9**, 249–255 (2020), DOI:10.1515/nanoph-2019-0340.
7. J. Lather, P. Bhatt, A. Thomas, T. W. Ebbesen, and J. George, *Cavity Catalysis by Cooperative Vibrational Strong Coupling of Reactant and Solvent Molecules*, Angew. Chem. Int. Ed. **58**, 10635–10638 (2019), DOI:10.1002/anie.201905407.
8. W. Ahn, J. F. Triana, F. Recabal, F. Herrera, and B. S. Simpkins, *Modification of ground-state chemical reactivity via light–matter coherence in infrared cavities*, Science **380**, 1165–1168 (2023), DOI:10.1126/science.ade7147.
9. M. V. Imperatore, J. B. Asbury, and N. C. Giebink, *Reproducibility of cavity-enhanced chemical reaction rates in the vibrational strong coupling regime*, J. Chem. Phys. **154**, 191103 (2021), DOI:10.1063/5.0046307.
10. G. D. Wiesehan and W. Xiong, *Negligible rate enhancement from reported cooperative vibrational strong coupling catalysis*, J. Chem. Phys. **155**, 241103 (2021), DOI:10.1063/5.0077549.
11. T. E. Li, A. Nitzan, and J. E. Subotnik, *On the origin of ground-state vacuum-field catalysis: Equilibrium consideration*, J. Chem. Phys. **152**, 234107 (2020), DOI:10.1063/5.0006472 (arXiv:2002.09977).
12. J. A. Campos-Gonzalez-Angulo and J. Yuen-Zhou, *Polaritonic normal modes in transition state theory*, J. Chem. Phys. **152**, 161101 (2020), DOI:10.1063/5.0007547 (arXiv:2003.06247).
13. X. Li, A. Mandal, and P. Huo, *Cavity frequency-dependent theory for vibrational polariton chemistry*, Nat. Commun. **12**, 1315 (2021), DOI:10.1038/s41467-021-21610-9.
14. A. Mandal, X. Li, and P. Huo, *Theory of vibrational polariton chemistry in the collective coupling regime*, J. Chem. Phys. **156**, 014101 (2022), DOI:10.1063/5.0074106 (arXiv:2107.04156).
15. M. Du, Y. R. Poh, and J. Yuen-Zhou, *Vibropolaritonic Reaction Rates in the Collective Strong Coupling Regime: Pollak–Grabert–Hänggi Theory*, J. Phys. Chem. C **127**, 5230–5237 (2023), DOI:10.1021/acs.jpcc.3c00122 (arXiv:2211.05820).
16. L. P. Lindoy, A. Mandal, and D. R. Reichman, *Quantum dynamical effects of vibrational strong coupling in chemical reactivity*, Nat. Commun. **14**, 2733 (2023), DOI:10.1038/s41467-023-38368-x (arXiv:2210.05550).
17. L. P. Lindoy, A. Mandal, and D. R. Reichman, *Investigating the collective nature of cavity-modified chemical kinetics under vibrational strong coupling*, Nanophotonics **13**, 2617–2633 (2024), DOI:10.1515/nanoph-2024-0026 (arXiv:2403.03951).
18. W. Ying and P. Huo, *Resonance theory of vibrational strong coupling enhanced polariton chemistry and the role of photonic mode lifetime*, Commun. Mater. **5**, 110 (2024), DOI:10.1038/s43246-024-00551-y.
19. W. Ying, M. A. D. Taylor, and P. Huo, *Resonance theory of vibrational polariton chemistry at the normal incidence*, Nanophotonics **13**, 2601–2615 (2024), DOI:10.1515/nanoph-2023-0685 (arXiv:2305.05005).
20. S. M. Vega, W. Ying, and P. Huo, *Theoretical Insights into the Resonant Suppression Effect in Vibrational Polariton Chemistry*, J. Am. Chem. Soc. **147**, 19727–19737 (2025), DOI:10.1021/jacs.5c03182.
21. M. R. Fiechter and M. K. Svendsen, *On intermolecular interactions in the Hamiltonian used in polaritonic chemistry*, arXiv:2509.15919 (2025/2026).
22. T. Botzung, D. Hagenmüller, S. Schütz, J. Dubail, G. Pupillo, and J. Schachenmayer, *Dark state semilocalization of quantum emitters in a cavity*, Phys. Rev. B **102**, 144202 (2020), DOI:10.1103/PhysRevB.102.144202 (arXiv:2003.07179).
23. M. Du and J. Yuen-Zhou, *Catalysis by Dark States in Vibropolaritonic Chemistry*, Phys. Rev. Lett. **128**, 096001 (2022), DOI:10.1103/PhysRevLett.128.096001 (arXiv:2104.07214).
24. D. Sidler, M. Ruggenthaler, and A. Rubio, *Collectively-Modified Intermolecular Electron Correlations: The Connection of Polaritonic Chemistry and Spin Glass Physics*, Chem. Rev. **126**, 4–27 (2026), DOI:10.1021/acs.chemrev.4c00711.
25. R. F. Grote and J. T. Hynes, *The stable states picture of chemical reactions. II. Rate constants for condensed and gas phase reaction models*, J. Chem. Phys. **73**, 2715–2732 (1980), DOI:10.1063/1.440485.
26. E. Pollak, H. Grabert, and P. Hänggi, *Theory of activated rate processes for arbitrary frequency dependent friction: Solution of the turnover problem*, J. Chem. Phys. **91**, 4073–4087 (1989), DOI:10.1063/1.456837.
27. P. Hänggi, P. Talkner, and M. Borkovec, *Reaction-rate theory: fifty years after Kramers*, Rev. Mod. Phys. **62**, 251–341 (1990), DOI:10.1103/RevModPhys.62.251.
