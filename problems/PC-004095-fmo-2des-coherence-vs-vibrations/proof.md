# Partial Result: Model-Level Polarization–KMS Separation of Excited-State Coherence from Vibrational Beats in Simulated FMO 2DES Spectra (PC-004095)

## 1. Executive Resolution and Problem Formulation

### 1.1 Scope & Conditional Model-Level Answer to PC-004095

**Partial result (model-level separation protocol on self-generated 2DES simulations):** Because this submission analyzes microscopic 3D 2DES spectra generated from explicit Frenkel–Holstein and TCL2–Strang models rather than fitting published or newly measured experimental FMO 2DES datasets at $77\text{ K}$ or room temperature, we establish a **model-level separation protocol and conditional persistence characterization**:
1. **Model-level distinguishability:** Within the microscopic Frenkel–Holstein model under explicit Assumptions `(H1)–(H4)` (Theorem 2), combining **(i) coherence-specific polarization projection** $\mathbf{P}_{\mathrm{CS}} = (\pi/4, -\pi/4, \pi/2, 0)$ ($\tfrac{1}{2}(S_{xyxy} - S_{xyyx})$), **(ii) Kubo–Martin–Schwinger (KMS) / detailed-balance complex rephasing (and non-rephasing) beating-map subtraction**, **(iii) complementary ESA spectral windowing**, and **(iv) a microscopic open-quantum-system model** isolates simulated excited-state coherence from nonadiabatically leaked ground-state bleach (GSB) vibrational beats. Applying the protocol directly to experimental FMO 2DES datasets remains an open next step.
2. **Conditional $77\text{ K}$ vs. $300\text{ K}$ persistence verdict:** Within our BChl 3–4 vibronic dimer benchmark (Section 4.3), the quantitative $77\text{ K}$ picosecond survival depends explicitly on the bath model (dropping $\sim 3\times$ from `7.08%` in Model A to `2.24%` in Model B) and on assumed vibrational parameters ($\gamma_{\mathrm{vib}}, s$, swept in Suite 3C); we also summarize the scope differences relative to full 7-site non-perturbative multi-mode simulations such as Lorenzoni *et al.* [1].

In particular, we establish four theorems and verify them independently by symbolic algebra and microscopic time-domain 3D 2DES simulations ($g \oplus S_1 \oplus S_2$ manifolds) of the BChl 3–4 FMO dimer:

1. **Why earlier single-observable 2DES criteria are insufficient (Theorem 1 & Proposition 1.2):**
   - All-parallel 2DES is overwhelmed by collinear ground-state bleach (GSB) vibrational beats.
   - Coherence-specific polarization $\mathbf{P}_{\mathrm{CS}}$ **identically extinguishes $100\%$** of population kinetics, downhill energy-transfer cross-peaks, adiabatic/monomer GSB beats (both diagonal and cross-peak), and purely intra-exciton $S_1$ vibrational beats via the exact Binet–Cauchy identity $W_{\mathrm{CS}} = \tfrac{1}{12}(\boldsymbol{\mu}_a\times\boldsymbol{\mu}_b)\cdot(\boldsymbol{\mu}_c\times\boldsymbol{\mu}_d)$.
   - **However**, in vibronically mixed aggregates like FMO, nonadiabatic vibronic mixing with angle $\phi$ generates non-collinear GSB dipole pairs $\boldsymbol{\mu}_{g0\to\tilde{\alpha}}\times\boldsymbol{\mu}_{\tilde{\alpha}\to g1} \propto \sin(2\phi)\,(\boldsymbol{\mu}_-\times\boldsymbol{\mu}_+) \neq \mathbf{0}$, causing ground-state vibrational beats to **leak into $\mathbf{P}_{\mathrm{CS}}$** (explaining the limitations noted by Lim *et al.* [13] and Lorenzoni *et al.* [1], and causing $100/100$ false-positive picosecond detections in our negative-control benchmark).

2. **Exact separation of ALL ground-state vibrational beats — under Hypotheses `(H1)–(H4)` and arbitrary static disorder (Theorem 2):**
   - For **any** polarization sequence $\mathbf{P}$, **any** nonadiabatic vibronic mixing, and **any** static disorder realization $\delta\boldsymbol{\epsilon}$, **provided Hypotheses `(H1)–(H4)` hold** (factorized electronic bath lineshape $F_{\mathrm{bath}}^{(\alpha,\beta)}$ independent of ground-state vibrational indices $(m,n)$ with zero correlated $S_0$–$S_1$ vibrational spectral diffusion, Hermiticity-preserving ground-state $t_2$-evolution, transform-limited pulses $E_1=E_2\in\mathbb{R}_+, E_3=E_4\in\mathbb{R}_+$, and vibration-independent optical dephasing $\delta\gamma = 0$), the KMS-calibrated rephasing residual
     $$\Delta\mathcal{B}_{\mathrm{R}}^{\mathrm{CS}}(\omega_1,\omega_3;\omega_2 \mid t_0) \;\equiv\; \mathcal{B}_{\mathrm{R}}^{\mathrm{CS}}(\omega_1,\omega_3;-\omega_2 \mid t_0) \;-\; e^{-\hbar\omega_2 / k_B T}\,\mathcal{B}_{\mathrm{R}}^{\mathrm{CS}}(\omega_1+\omega_2,\omega_3-\omega_2;+\omega_2 \mid t_0)$$
     **cancels ground-state vibrational coherence identically** (up to the window Fourier sidelobe floor). When finite vibrational optical broadening $\delta\gamma = \tfrac{1}{2}\gamma_v$ differentiates $|g,1\rangle\langle\alpha|$ from $|g,0\rangle\langle\alpha|$ in a Markovian Lorentzian lineshape, it satisfies the exact $L^2$ upper bound
     $$\big\|\Delta\mathcal{B}_{\mathrm{R,GSB}}^{\mathrm{CS}}(\cdot;\omega_2\mid t_0)\big\|_{L^2} \;\le\; \frac{\sqrt{2}\,\delta\gamma}{2\Gamma_{\mathrm{opt}}(T)+\delta\gamma}\,e^{-\hbar\omega_2/k_B T}\,\big\|\mathcal{B}_{\mathrm{R,GSB}}^{\mathrm{CS}}(\cdot;+\omega_2\mid t_0)\big\|_{L^2}.$$
   - Combined with $\mathbf{P}_{\mathrm{CS}}$ in the simulated BChl 3–4 dimer (`include_vib_lw=True` with Lorentzian/cumulant optical lineshape), this suppresses total GSB contamination by **$1.10\times 10^5\times$ at $77\text{ K}$** and **$4.08\times 10^3\times$ at $300\text{ K}$** at $\omega_2 = 180\text{ cm}^{-1}$, while preserving the excited-state fraction $(1 - e^{-\hbar\omega_2/k_B T})$ (**$96.5\%$ at $77\text{ K}$**, **$57.8\%$ at $300\text{ K}$** for $180\text{ cm}^{-1}$; **$97.5\%$ at $300\text{ K}$** for $770\text{ cm}^{-1}$). The upper-left two-exciton ESA window ($\omega_3 > \omega_{\max}(S_1) + 2\Gamma_{\mathrm{opt}}$) and the analogous non-rephasing KMS residual provide independent cross-checks.

3. **Quantitative persistence verdict on the picosecond energy-transfer scale at $77\text{ K}$ vs. room temperature ($300\text{ K}$) (Theorem 3):**
   Accounting explicitly for realistic FMO static disorder ($\mathrm{FWHM} = 90\text{ cm}^{-1}$ on sites $1,2,4\text{--}7$ and $54\text{ cm}^{-1}$ on site $3$ [5]) and comparing both the structured Adolphs–Renger/Rätsep–Freiberg bath (**Model A**: $J_{\mathrm{AR}}$ with $S_0=0.29$, $\lambda_{\mathrm{AR}}=22.70\text{ cm}^{-1}$, plus discrete underdamped intra-pigment modes [1,6,11]) and the optical-linewidth-anchored strong-continuum bath (**Model B**: $J_{\mathrm{AR}} + J_{\mathrm{Drude}}(\lambda_D=60\text{ cm}^{-1}, \gamma_D=100\text{ cm}^{-1})$, matching Duan *et al.*'s experimental optical dephasing [2,5]), the excited-state response splits sharply into **two distinct regimes**:
   - **Purely electronic interexciton coherence ($|E_\alpha\rangle\langle E_\beta|$ at excitonic gap $\Delta_{\alpha\beta}$): DOES NOT persist to $1\text{ ps}$ in an FMO ensemble at either $77\text{ K}$ or $300\text{ K}$.** Static disorder alone imposes a universal Gaussian inhomogeneous ceiling $\tau_{\mathrm{inh}} \in [223, 394]\text{ fs}$ across all strongly coupled FMO pairs ($448\text{ fs}$ for the refined 2025 Hamiltonian [1]). Together with bath pure dephasing and exciton relaxation, ensemble $1/e$ lifetimes are $\tau_{\mathrm{el}}^{\mathrm{ens}}(77\text{ K}) = 156\text{--}214\text{ fs}$ (Model A) / $75\text{--}87\text{ fs}$ (Model B) and $\tau_{\mathrm{el}}^{\mathrm{ens}}(300\text{ K}) = 84\text{--}85\text{ fs}$ (Model A) / $33\text{--}38\text{ fs}$ (Model B), leaving ensemble amplitude $\le 1.4\times 10^{-4}$ at $t_2 = 1\text{ ps}$.
   - **Vibronically mixed excited-state coherence (frequency-locked to underdamped intra-pigment modes $\omega_k$, electronic mixing weight $x = \sin^2\phi$):** Protected by the exact **$x$ vs. $x^2$ scaling law** (cross-polarized amplitude $\propto x$, while both static-disorder frequency variance and bath pure-dephasing scale as **$x^2 = \sin^4\phi$**):
     * **At $77\text{ K}$: YES — persists onto the picosecond energy-transfer timescale.** Because $k_B T = 53.5\text{ cm}^{-1} < \Delta_{12}, \Delta_{36}$, thermal upward escape from $|E_1\rangle$ and metastable $|E_3\rangle$ is Boltzmann-suppressed ($\Gamma_{E_1}^{-1} \approx 1.5\text{--}2.5\text{ ps}$). In the disordered FMO BChl 3–4 vibronic dimer, the resonant $180\text{ cm}^{-1}$ excited-state coherence decays with **$\tau_{\mathrm{exc}}^{\mathrm{ens}}(77\text{ K}) = 1.33\text{ ps}$** (Model A, late $[0.5, 1.5]\text{ ps}$ AC-RMS $= 7.08\%$ of early $[0, 0.3]\text{ ps}$ coherence; $2.24\%$ under Model B), and the high-frequency $770\text{ cm}^{-1}$ mode persists at $3.04\%$ (Model A) / $1.59\%$ (Model B).
     * **At $300\text{ K}$ (near room temperature): NO functionally dominant picosecond electronic/resonant-vibronic coherence survives in the ensemble; only sub-percent weakly-mixed vibronic tails persist.** At $300\text{ K}$, $k_B T = 208.5\text{ cm}^{-1} > \Delta_{12}$, opening rapid upward thermal population relaxation ($\Gamma_{E_1}^{-1} \approx 140\text{--}240\text{ fs}$) and strong non-Markovian Debye–Waller pure dephasing. Consequently, the near-resonant $180\text{ cm}^{-1}$ excited-state coherence decays with **$\tau_{\mathrm{exc}}^{\mathrm{ens}}(300\text{ K}) = 305\text{ fs}$** even under weak continuum Model A (late $[0.5, 1.5]\text{ ps}$ AC-RMS $= 0.39\%$ in Model A and $0.01\%$ in Model B). Only weakly-mixed high-frequency intra-pigment modes ($\omega_k \sim 770\text{ cm}^{-1}$, $x \approx 0.014$, $x^2 \approx 2\times 10^{-4}$) remain fully immune to static disorder (`Single = 0.30%`, `Ens = 0.30%` under Model A; `0.13%` under Model B), carrying picosecond decay constants at sub-percent amplitude.

4. **Statistical certifiability and experimental SNR thresholds (Theorem 4):**
   Using a bias-corrected Polarization–KMS generalized likelihood ratio test (GLRT), we achieve **$0/100$ false positives ($0\%$ FPR)** at $5\sigma$ against a pure ground-state vibrational negative control (where naive $\mathbf{P}_{\mathrm{CS}}$ fails $100/100$), blindly recover $\hat{\tau}_{\mathrm{exc}}(77\text{ K}) = 1325\text{ fs}$ (true $1326\text{ fs}$, $0.1\%$ error) and $\hat{\tau}_{\mathrm{exc}}(300\text{ K}) = 305\text{ fs}$ (true $305\text{ fs}$, $0.1\%$ error), and prove that $5\sigma$ matched-filter certification requires early-time cross-polarized $\mathrm{SNR}_{\min} \approx 12\text{--}40$ at $77\text{ K}$ (readily achievable in phase-stabilized 2DES) versus $\mathrm{SNR}_{\min} \approx 2.6\times 10^2$ (Model A, $180\text{ cm}^{-1}$) to $\sim 10^3\text{--}10^4$ (Model B / $770\text{ cm}^{-1}$) at $300\text{ K}$, quantitatively explaining why conventional room-temperature 2DES ($\mathrm{SNR} \sim 10^2$) observed null late-time electronic coherence [5] while resolving how high-SNR polarization-KMS 2DES can experimentally discriminate between Models A and B.

---

### 1.2 Microscopic Model of FMO and Third-Order 2DES Response

We model an FMO monomer ($N = 7$ bacteriochlorophyll $a$ pigments, or a strongly coupled quasi-dimer subunit such as BChl 3–4 or BChl 1–2) in the electronic ground ($S_0$), singly-excited ($S_1$), and doubly-excited ($S_2$) Frenkel–Holstein manifolds [1,6,11,14]:
$$H = H_g \oplus H_{S_1} \oplus H_{S_2} + H_{\mathrm{bath}} + H_{\mathrm{sb}},$$
where the local intra-pigment vibrational modes $\{b_{n,k}, b_{n,k}^\dagger\}$ of frequency $\omega_k$ and Huang–Rhys factor $s_k$ enter non-perturbatively in the system Hamiltonian:
$$H_g = \sum_{n=1}^N \sum_k \hbar\omega_k b_{n,k}^\dagger b_{n,k},$$
$$H_{S_1} = \sum_{n=1}^N (\epsilon_n + \delta\epsilon_n)|n\rangle\langle n| + \sum_{n\neq m} V_{nm}|n\rangle\langle m| + H_g + \sum_{n=1}^N |n\rangle\langle n| \sum_k \hbar\omega_k \sqrt{s_k}\big(b_{n,k} + b_{n,k}^\dagger\big),$$
$$H_{S_2} = \sum_{n<m} \big(\epsilon_n + \delta\epsilon_n + \epsilon_m + \delta\epsilon_m\big)|nm\rangle\langle nm| + H_{S_2,\mathrm{coupl}} + H_g + \sum_{n<m} |nm\rangle\langle nm|\sum_k \hbar\omega_k\sqrt{s_k}\big(b_{n,k}+b_{n,k}^\dagger + b_{m,k}+b_{m,k}^\dagger\big).$$
Static conformational disorder enters through independent Gaussian site-energy shifts $\delta\epsilon_n \sim \mathcal{N}(0, \sigma_n^2)$ [5,6]. Each pigment also couples locally via $S_n = |n\rangle\langle n|$ to an uncorrelated protein thermal bath with spectral density $J_{\mathrm{bath}}(\omega)$ and bath correlation function
$$C(t) = \int_0^\infty d\omega\, J_{\mathrm{bath}}(\omega)\left[\coth\!\left(\frac{\hbar\omega}{2k_B T}\right)\cos(\omega t) - i\sin(\omega t)\right],$$
normalized so that the reorganization energy is $\lambda = \int_0^\infty [J(\omega)/\omega]\,d\omega$ [1]. The underdamped intra-pigment modes undergo weak vibrational relaxation $\gamma_k = (1\text{ ps})^{-1} \approx 5.309\text{ cm}^{-1}$ [1,11] via thermal Lindblad dissipators acting on the undisplaced modes $b_{n,k}$ in $S_0$ and the exact displaced modes $\tilde{b}_{n,k} = b_{n,k} + \sqrt{s_k}|n\rangle\langle n|$ in $S_1$.

In the exact vibronic eigenbases $\{|g,m\rangle\}$ of $H_g$ (energies $E_{g,m}$, Boltzmann weights $p_m = Z_g^{-1} e^{-E_{g,m}/k_B T}$), $\{|\alpha\rangle\}$ of $H_{S_1}$ (energies $E_\alpha$), and $\{|f\rangle\}$ of $H_{S_2}$ (energies $E_f$), the transition dipole operators are $\boldsymbol{\mu}_{\alpha,gm} = \langle\alpha|\hat{\boldsymbol{\mu}}|g,m\rangle$ and $\boldsymbol{\mu}_{f,\alpha} = \langle f|\hat{\boldsymbol{\mu}}|\alpha\rangle$. Under impulsive or finite-bandwidth four-wave-mixing pulses with polarizations $\mathbf{P} = (\mathbf{e}_1,\mathbf{e}_2,\mathbf{e}_3,\mathbf{e}_4)$, the third-order 2DES signal splits into **rephasing** ($\mathbf{k}_{\mathrm{I}} = -\mathbf{k}_1+\mathbf{k}_2+\mathbf{k}_3$: $R_3$ GSB, $R_2$ SE, $R_1^*$ ESA) and **non-rephasing** ($\mathbf{k}_{\mathrm{II}} = +\mathbf{k}_1-\mathbf{k}_2+\mathbf{k}_3$: $R_4$ GSB, $R_5$ SE, $R_6$ ESA) Liouville pathways [15,16].

---

## 2. Theorem 1: Exact $\mathrm{SO}(3)$ Binet–Cauchy Polarization Extinction and Nonadiabatic GSB Leakage

### 2.1 Theorem 1 (Coherence-Specific Binet–Cauchy Identity)

Let $\mathbf{e}_1,\mathbf{e}_2,\mathbf{e}_3,\mathbf{e}_4 \in \mathbb{R}^3$ be linear polarization unit vectors and $\boldsymbol{\mu}_a,\boldsymbol{\mu}_b,\boldsymbol{\mu}_c,\boldsymbol{\mu}_d \in \mathbb{R}^3$ be the four molecular transition dipole vectors of any third-order Liouville pathway. Over an isotropic ensemble in $\mathrm{SO}(3)$, the orientational average is [8,9]
$$W_{\mathbf{P}}(\boldsymbol{\mu}_a,\boldsymbol{\mu}_b,\boldsymbol{\mu}_c,\boldsymbol{\mu}_d) \equiv \left\langle (\mathbf{e}_1\cdot\boldsymbol{\mu}_a)(\mathbf{e}_2\cdot\boldsymbol{\mu}_b)(\mathbf{e}_3\cdot\boldsymbol{\mu}_c)(\mathbf{e}_4\cdot\boldsymbol{\mu}_d)\right\rangle_{\mathrm{SO}(3)} = \frac{1}{30}\,\mathbf{p}^{\!\top}\mathbf{M}\,\mathbf{I}_{\mathrm{mol}},$$
where
$$\mathbf{p} = \begin{pmatrix} (\mathbf{e}_1\cdot\mathbf{e}_2)(\mathbf{e}_3\cdot\mathbf{e}_4) \\ (\mathbf{e}_1\cdot\mathbf{e}_3)(\mathbf{e}_2\cdot\mathbf{e}_4) \\ (\mathbf{e}_1\cdot\mathbf{e}_4)(\mathbf{e}_2\cdot\mathbf{e}_3) \end{pmatrix}, \qquad \mathbf{M} = \begin{pmatrix} 4 & -1 & -1 \\ -1 & 4 & -1 \\ -1 & -1 & 4 \end{pmatrix}, \qquad \mathbf{I}_{\mathrm{mol}} = \begin{pmatrix} (\boldsymbol{\mu}_a\cdot\boldsymbol{\mu}_b)(\boldsymbol{\mu}_c\cdot\boldsymbol{\mu}_d) \\ (\boldsymbol{\mu}_a\cdot\boldsymbol{\mu}_c)(\boldsymbol{\mu}_b\cdot\boldsymbol{\mu}_d) \\ (\boldsymbol{\mu}_a\cdot\boldsymbol{\mu}_d)(\boldsymbol{\mu}_b\cdot\boldsymbol{\mu}_c) \end{pmatrix}.$$

**Claim 1.1.** *Under the coherence-specific polarization sequence $\mathbf{P}_{\mathrm{CS}} = (\pi/4, -\pi/4, \pi/2, 0)$ (where $\mathbf{e}_1 = \tfrac{\hat{\mathbf{x}}+\hat{\mathbf{y}}}{\sqrt{2}}$, $\mathbf{e}_2 = \tfrac{\hat{\mathbf{x}}-\hat{\mathbf{y}}}{\sqrt{2}}$, $\mathbf{e}_3 = \hat{\mathbf{y}}$, $\mathbf{e}_4 = \hat{\mathbf{x}}$), which equals identically the Cartesian difference $\tfrac{1}{2}(S_{xyxy} - S_{xyyx})$, the orientational factor satisfies the exact Binet–Cauchy cross-product identity:*
$$W_{\mathrm{CS}}(\boldsymbol{\mu}_a,\boldsymbol{\mu}_b,\boldsymbol{\mu}_c,\boldsymbol{\mu}_d) \;=\; \frac{1}{12}\big(\boldsymbol{\mu}_a \times \boldsymbol{\mu}_b\big)\cdot\big(\boldsymbol{\mu}_c \times \boldsymbol{\mu}_d\big).$$

*Proof.* Direct evaluation gives $\mathbf{e}_1\cdot\mathbf{e}_2 = 0$, $\mathbf{e}_3\cdot\mathbf{e}_4 = 0$, $\mathbf{e}_1\cdot\mathbf{e}_3 = \tfrac{1}{\sqrt{2}}$, $\mathbf{e}_2\cdot\mathbf{e}_4 = \tfrac{1}{\sqrt{2}}$, $\mathbf{e}_1\cdot\mathbf{e}_4 = \tfrac{1}{\sqrt{2}}$, and $\mathbf{e}_2\cdot\mathbf{e}_3 = -\tfrac{1}{\sqrt{2}}$, so $\mathbf{p}_{\mathrm{CS}} = (0, \tfrac{1}{2}, -\tfrac{1}{2})^\top = \tfrac{1}{2}(\mathbf{p}_{xyxy} - \mathbf{p}_{xyyx})$. Multiplying by $\tfrac{1}{30}\mathbf{M}$ gives
$$\frac{1}{30}\mathbf{p}_{\mathrm{CS}}^{\!\top}\mathbf{M} = \frac{1}{30}\left(0,\; \frac{5}{2},\; -\frac{5}{2}\right) = \frac{1}{12}\big(0,\; 1,\; -1\big).$$
Hence
$$W_{\mathrm{CS}} = \frac{1}{12}\Big[(\boldsymbol{\mu}_a\cdot\boldsymbol{\mu}_c)(\boldsymbol{\mu}_b\cdot\boldsymbol{\mu}_d) - (\boldsymbol{\mu}_a\cdot\boldsymbol{\mu}_d)(\boldsymbol{\mu}_b\cdot\boldsymbol{\mu}_c)\Big] = \frac{1}{12}\big(\boldsymbol{\mu}_a\times\boldsymbol{\mu}_b\big)\cdot\big(\boldsymbol{\mu}_c\times\boldsymbol{\mu}_d\big)$$
by the Binet–Cauchy vector identity. $\square$

### 2.2 Corollary 1.1 (Exact Extinction of Adiabatic GSB, Populations, and Intra-Exciton Vibrations)

For any two transition dipoles $\boldsymbol{\mu}_\alpha, \boldsymbol{\mu}_\beta$ separated by angle $\theta_{\alpha\beta}$:
1. **Type I ordering $(\boldsymbol{\mu}_\alpha, \boldsymbol{\mu}_\alpha, \boldsymbol{\mu}_\beta, \boldsymbol{\mu}_\beta)$:** $\boldsymbol{\mu}_\alpha \times \boldsymbol{\mu}_\alpha = \mathbf{0} \implies W_{\mathrm{CS}} \equiv 0$. Consequently, **100% of diagonal and downhill energy-transfer population pathways**, **100% of single-pigment / adiabatic-Condon GSB vibrational pathways (both diagonal and cross-peak, for arbitrary angle $\theta_{\alpha\beta}$!)**, and **100% of purely intra-exciton $S_1$ vibrational wavepackets** ($|E_\alpha, 1\rangle\langle E_\alpha, 0|$ without electronic mixing) **vanish identically** for every static disorder realization, every vibrational frequency, every Huang–Rhys factor, and every temperature $T$.
2. **Type II ordering $(\boldsymbol{\mu}_\alpha, \boldsymbol{\mu}_\beta, \boldsymbol{\mu}_\alpha, \boldsymbol{\mu}_\beta)$ (Rephasing inter-electronic coherence):** $W_{\mathrm{CS}} = +\tfrac{1}{12}|\boldsymbol{\mu}_\alpha\times\boldsymbol{\mu}_\beta|^2 = +\tfrac{1}{12}\mu_\alpha^2\mu_\beta^2\sin^2\theta_{\alpha\beta} > 0$.
3. **Type III ordering $(\boldsymbol{\mu}_\alpha, \boldsymbol{\mu}_\beta, \boldsymbol{\mu}_\beta, \boldsymbol{\mu}_\alpha)$ (Non-rephasing inter-electronic coherence):** $W_{\mathrm{CS}} = -\tfrac{1}{12}\mu_\alpha^2\mu_\beta^2\sin^2\theta_{\alpha\beta} < 0$.

Notice also that the cross-peak-specific sequence $\mathbf{P}_{\mathrm{CP}} = (\pi/3, -\pi/3, 0, 0)$ [9] does **not** extinguish Type I pathways ($W_{\mathrm{CP}}^{\mathrm{Type\,I}} = -\tfrac{1}{12}\sin^2\theta_{\alpha\beta} \neq 0$), so it still passes adiabatic cross-peak GSB and population-transfer peaks, whereas $\mathbf{P}_{\mathrm{CS}}$ eliminates all Type I pathways identically.

### 2.3 Proposition 1.2 (Exact Nonadiabatic Vibronic GSB Leakage into $\mathbf{P}_{\mathrm{CS}}$)

*In a coupled excitonic aggregate with nonadiabatic vibronic mixing (the Tiwari–Peters–Jonas mechanism [7]), $\mathbf{P}_{\mathrm{CS}}$ alone does NOT fully extinguish ground-state vibrational beats.*

*Proof.* Consider two coupled excitons $|E_-\rangle, |E_+\rangle$ (non-collinear transition dipoles $\boldsymbol{\mu}_-, \boldsymbol{\mu}_+$ at angle $\theta$) coupled to an anticorrelated vibrational mode $b_- = \tfrac{1}{\sqrt{2}}(b_1 - b_2)$ with effective Huang–Rhys factor $s_{\mathrm{eff}}$ [7,10]. Off-diagonal vibronic coupling mixes $|E_-, 1_-\rangle$ and $|E_+, 0_-\rangle$ into the vibronic eigenstate
$$|\tilde{\alpha}\rangle = \cos\phi\,|E_-, 1_-\rangle + \sin\phi\,|E_+, 0_-\rangle, \qquad \tan(2\phi) = \frac{\sqrt{2}\,\omega_v\sqrt{s_v}\sin(2\theta_{\mathrm{ex}})}{\Delta - \omega_v}.$$
Expanding Franck–Condon overlaps to $O(\sqrt{s_{\mathrm{eff}}})$ ($\langle 0|0\rangle \approx 1$, $\langle 0|1\rangle_{\mathrm{disp}} = +\sqrt{s_{\mathrm{eff}}}$, $\langle 1|0\rangle_{\mathrm{disp}} = -\sqrt{s_{\mathrm{eff}}}$), the two transition dipole vectors entering the first two interactions of a GSB pathway $|g,0\rangle\langle g,0| \to |g,0\rangle\langle\tilde{\alpha}| \to |g,0\rangle\langle g,1|$ are
$$\boldsymbol{\mu}_{g0\to\tilde{\alpha}} = \sqrt{s_{\mathrm{eff}}}\cos\phi\,\boldsymbol{\mu}_- + \sin\phi\,\boldsymbol{\mu}_+, \qquad \boldsymbol{\mu}_{\tilde{\alpha}\to g1} = \cos\phi\,\boldsymbol{\mu}_- - \sqrt{s_{\mathrm{eff}}}\sin\phi\,\boldsymbol{\mu}_+.$$
Their cross product is non-zero:
$$\boldsymbol{\mu}_{g0\to\tilde{\alpha}} \times \boldsymbol{\mu}_{\tilde{\alpha}\to g1} \;=\; -\frac{1}{2}(1 + s_{\mathrm{eff}})\sin(2\phi)\,(\boldsymbol{\mu}_- \times \boldsymbol{\mu}_+) \;\neq\; \mathbf{0}$$
whenever $\sin(2\phi)\sin\theta \neq 0$. Thus, nonadiabatically borrowed ground-state vibrational coherence leaks into $\mathbf{P}_{\mathrm{CS}}$ with amplitude $O(\sin^2 2\phi)$. In our microscopic FMO BChl 3–4 dimer (Section 5), $\mathbf{P}_{\mathrm{CS}}$ suppresses GSB by $110.3\times$ at $77\text{ K}$ and only $25.6\times$ at $300\text{ K}$, leaving enough residual ground-state vibrational beat to trigger $100\%$ false positives at $t_2 \in [0.5, 1.5]\text{ ps}$ if $\mathbf{P}_{\mathrm{CS}}$ is used alone. $\square$

---

## 3. Theorem 2: Exact KMS / Detailed-Balance Cancellation of ALL Ground-State Vibrational Beats and Complementary ESA Isolation

To eliminate **100% of residual nonadiabatic GSB leakage** without sacrificing excited-state sensitivity — and without requiring knowledge of the vibronic mixing angles $\phi$, static disorder realizations $\delta\boldsymbol{\epsilon}$, or non-Markovian protein bath details — we exploit an exact microscopic detailed-balance symmetry of the ground-state Liouville pathways $R_3$ and $R_4$.

### 3.1 Lemma 2.1 (Universal Polarization Swap Invariance)

*For EVERY polarization sequence $\mathbf{P} = (\mathbf{e}_1,\mathbf{e}_2,\mathbf{e}_3,\mathbf{e}_4)$ and EVERY quadruple of transition dipole vectors $(\boldsymbol{\mu}_a,\boldsymbol{\mu}_b,\boldsymbol{\mu}_c,\boldsymbol{\mu}_d)$,*
$$W_{\mathbf{P}}(\boldsymbol{\mu}_a,\boldsymbol{\mu}_b,\boldsymbol{\mu}_c,\boldsymbol{\mu}_d) \;=\; W_{\mathbf{P}}(\boldsymbol{\mu}_b,\boldsymbol{\mu}_a,\boldsymbol{\mu}_d,\boldsymbol{\mu}_c).$$

*Proof.* Under $(a,b,c,d) \mapsto (b,a,d,c)$, all three entries of $\mathbf{I}_{\mathrm{mol}}$ are identically invariant: $(\boldsymbol{\mu}_b\cdot\boldsymbol{\mu}_a)(\boldsymbol{\mu}_d\cdot\boldsymbol{\mu}_c) = I_1$, $(\boldsymbol{\mu}_b\cdot\boldsymbol{\mu}_d)(\boldsymbol{\mu}_a\cdot\boldsymbol{\mu}_c) = I_2$, and $(\boldsymbol{\mu}_b\cdot\boldsymbol{\mu}_c)(\boldsymbol{\mu}_a\cdot\boldsymbol{\mu}_d) = I_3$. Hence $\tfrac{1}{30}\mathbf{p}^{\!\top}\mathbf{M}\mathbf{I}_{\mathrm{mol}}$ is identically unchanged for every $\mathbf{p} \in \mathbb{R}^3$. $\square$

### 3.2 Theorem 2 (Exact KMS-GSB Extinction, Non-Markovian/Disorder Invariance, and Exact Finite-Linewidth Bound)

For a waiting-time window $w(t_2 - t_0)$ (normalized, real, sidelobe-suppressed, e.g., 4-term Blackman–Harris) centered at $t_0$, define the **$t_2 = 0$ phase-referenced** complex beating maps
$$\mathcal{B}_{\mathrm{R}}^{(\mathbf{P})}(\omega_1,\omega_3;\omega_2\mid t_0) \;\equiv\; \int_0^\infty dt_2\, w(t_2 - t_0)\,e^{-i\omega_2 t_2}\,\tilde{S}_{\mathrm{R}}^{(\mathbf{P})}(\omega_1, t_2, \omega_3),$$
$$\mathcal{B}_{\mathrm{NR}}^{(\mathbf{P})}(\omega_1,\omega_3;\omega_2\mid t_0) \;\equiv\; \int_0^\infty dt_2\, w(t_2 - t_0)\,e^{-i\omega_2 t_2}\,\tilde{S}_{\mathrm{NR}}^{(\mathbf{P})}(\omega_1, t_2, \omega_3),$$
where $\tilde{S}_{\mathrm{R}}(\omega_1,t_2,\omega_3) = \int_0^\infty dt_1 \int_0^\infty dt_3\, e^{-i\omega_1 t_1 + i\omega_3 t_3} S_{\mathrm{R}}(t_1,t_2,t_3)$ and $\tilde{S}_{\mathrm{NR}}(\omega_1,t_2,\omega_3) = \int_0^\infty dt_1 \int_0^\infty dt_3\, e^{+i\omega_1 t_1 + i\omega_3 t_3} S_{\mathrm{NR}}(t_1,t_2,t_3)$. For any beat frequency $\omega_2 > 0$, define the **KMS-calibrated residuals**
$$\Delta\mathcal{B}_{\mathrm{R}}^{(\mathbf{P})}(\omega_1,\omega_3;\omega_2\mid t_0) \;\equiv\; \mathcal{B}_{\mathrm{R}}^{(\mathbf{P})}(\omega_1,\omega_3;-\omega_2\mid t_0) \;-\; e^{-\hbar\omega_2 / k_B T}\,\mathcal{B}_{\mathrm{R}}^{(\mathbf{P})}(\omega_1+\omega_2,\omega_3-\omega_2;+\omega_2\mid t_0),$$
$$\Delta\mathcal{B}_{\mathrm{NR}}^{(\mathbf{P})}(\omega_1,\omega_3;\omega_2\mid t_0) \;\equiv\; \mathcal{B}_{\mathrm{NR}}^{(\mathbf{P})}(\omega_1,\omega_3;+\omega_2\mid t_0) \;-\; e^{-\hbar\omega_2 / k_B T}\,\mathcal{B}_{\mathrm{NR}}^{(\mathbf{P})}(\omega_1+\omega_2,\omega_3+\omega_2;-\omega_2\mid t_0).$$

Then, **strictly under the following model hypotheses `(H1)–(H4)`**, for every realization of static disorder $\delta\boldsymbol{\epsilon}$ (and hence the disorder-averaged ensemble), every polarization sequence $\mathbf{P}$, arbitrary nonadiabatic vibronic mixing, and arbitrary ground/excited vibrational level anharmonicity:
- **`(H1)` Index-independent factorized bath lineshape:** The $t_1$–$t_3$ electronic-bath lineshape $F_{\mathrm{bath}}^{(\alpha,\beta)}(t_1,t_2,t_3)$ factorizes cleanly from the waiting-time vibrational propagator $G_{mn,mn}(t_2)$ and depends only on the singly-excited eigenindices $(\alpha,\beta)$, with zero ground-state vibrational spectral diffusion or $(m,n)$-dependent bath reorganization.
- **`(H2)` Equal optical dephasing ($\delta\gamma = 0$) for exact cancellation:** All transitions $|g,m\rangle\langle\alpha|$ sharing electronic index $\alpha$ carry identical optical lineshapes in Part 1 (while Part 2 treats finite vibrational optical broadening $\delta\gamma = \frac{1}{2}\gamma_v$ in the Markovian 2D Lorentzian limit).
- **`(H3)` Real transition dipoles & transform-limited symmetric pulses:** $\boldsymbol{\mu}_{gn,\alpha} = \boldsymbol{\mu}_{\alpha,gn}$ and $E_1(\omega) = E_2(\omega) \in \mathbb{R}_+$, $E_3(\omega) = E_4(\omega) \in \mathbb{R}_+$.
- **`(H4)` Hermiticity-preserving ground-state $t_2$ propagator:** $G_{nm,nm}(t_2) = G_{mn,mn}^*(t_2)$ with phase reference fixed at $t_2 = 0$.

1. **Exact GSB extinction strictly within `(H1)–(H4)` ($\delta\gamma = 0$), up to the window Fourier sidelobe floor:**
   $$\Delta\mathcal{B}_{\mathrm{R,GSB}}^{(\mathbf{P})}(\omega_1,\omega_3;\omega_2\mid t_0) \;\equiv\; 0, \qquad \Delta\mathcal{B}_{\mathrm{NR,GSB}}^{(\mathbf{P})}(\omega_1,\omega_3;\omega_2\mid t_0) \;\equiv\; 0$$
   ($\le 10^{-5}$ numerically for a $1\text{ ps}$ 4-term Blackman–Harris window at $\omega_2 = 180\text{ cm}^{-1}$; verified in Suite 4 using the factorized cumulant/Lorentzian optical lineshape with `include_vib_lw=False`).

2. **$L^2$ residual upper bound under finite Markovian vibrational optical-dephasing perturbation ($\delta\gamma = \tfrac{1}{2}\gamma_v > 0$, relaxing `(H2)` in Lorentzian lineshapes):**
   When $|g,n\rangle\langle\alpha|$ carries a 2D Lorentzian lineshape with optical dephasing width $\Gamma_{\mathrm{opt}}(T) + v_n\delta\gamma$, every $0\leftrightarrow 1$ GSB pathway obeys the $L^2(\mathbb{R}^2_{\omega_1,\omega_3})$ bound
   $$\big\|\Delta\mathcal{B}_{\mathrm{R,GSB}}^{(\mathbf{P})}(\cdot;\omega_2\mid t_0)\big\|_{L^2} \;\le\; \varepsilon_{\mathrm{KMS}}(\omega_2, T)\,\big\|\mathcal{B}_{\mathrm{R,GSB}}^{(\mathbf{P})}(\cdot;+\omega_2\mid t_0)\big\|_{L^2}, \qquad \varepsilon_{\mathrm{KMS}}(\omega_2,T) \;\equiv\; \frac{\sqrt{2}\,\delta\gamma}{2\Gamma_{\mathrm{opt}}(T)+\delta\gamma}\,e^{-\hbar\omega_2/k_B T}$$
   (verified in Suite 4 with `include_vib_lw=True`).

3. **Non-cancellation of excited-state coherences (SE + ESA):**
   For any excited-state coherence $|\beta\rangle\langle\alpha|$ ($E_\beta - E_\alpha = \hbar\omega_2 > 0$) originating from $|g,0\rangle$, both its $-\omega_2$ upper cross-peak $(\omega_{\alpha,g0},\omega_{\beta,g0})$ and its $+\omega_2$ conjugate lower cross-peak $(\omega_{\beta,g0},\omega_{\alpha,g0})$ carry full $O(p_0)$ weight without Boltzmann suppression, so $\Delta\mathcal{B}_{\mathrm{R,SE}}^{(\mathbf{P})}$ retains the non-zero fraction
   $$\eta_{\mathrm{exc}}(\omega_2, T) = 1 - e^{-\hbar\omega_2 / k_B T}$$
   (**$96.54\%$ at $77\text{ K}$** and **$57.82\%$ at $300\text{ K}$** for $\omega_2 = 180\text{ cm}^{-1}$; **$97.51\%$ at $300\text{ K}$** for $\omega_2 = 770\text{ cm}^{-1}$).

4. **Strict GSB-free ESA complement:**
   In the upper-left two-exciton ESA spectral region $\Omega_{\mathrm{ESA}} = \{(\omega_1,\omega_3) : \omega_3 > \omega_{\max}(S_1) + 2\Gamma_{\mathrm{opt}}\}$ (or an $S_1 \to S_n$ probe window outside the $S_0 \to S_1$ absorption band), GSB transition dipole strength vanishes identically, so $\mathcal{B}_{\mathrm{R}}^{\mathrm{CS}}|_{\Omega_{\mathrm{ESA}}}$ isolates pure excited-state coherence directly.

*Proof.* Write the exact rephasing GSB response $R_3(t_1,t_2,t_3)$ for a single disorder realization $\delta\boldsymbol{\epsilon}$:
$$R_3(t_1,t_2,t_3) = \sum_{m,n,\alpha,\beta} p_m\, W_{\mathbf{P}}\big(\boldsymbol{\mu}_{gm,\alpha},\boldsymbol{\mu}_{\alpha,gn},\boldsymbol{\mu}_{\beta,gm},\boldsymbol{\mu}_{gn,\beta}\big)\, \mathcal{E}_{m,n;\alpha,\beta}\, F_{\mathrm{bath}}^{(\alpha,\beta)}(t_1,t_2,t_3)\, G_{mn,mn}(t_2)\, e^{+i(\omega_\alpha-\omega_{gm})t_1}\, e^{-i(\omega_\beta-\omega_{gn})t_3},$$
where $G_{mn,mn}(t_2) = e^{+i(\omega_{gn}-\omega_{gm})t_2 - \gamma_{mn} t_2}$ is the ground-state waiting-time propagator (or its exact Hermiticity-preserving Lindblad generalization $G_{n'm',nm}(t_2) = G_{m'n',mn}^*(t_2)$), $\mathcal{E}_{m,n;\alpha,\beta} = E_1^*(\omega_{\alpha,gm})E_2(\omega_{\alpha,gn})E_3(\omega_{\beta,gm})E_4^*(\omega_{\beta,gn})$ is the finite-pulse spectral product, and $F_{\mathrm{bath}}^{(\alpha,\beta)}(t_1,t_2,t_3)$ is the exact (generally non-Markovian) protein-bath four-point lineshape function. Because the electronic-bath coupling $H_{\mathrm{sb}} = \sum_n |n\rangle\langle n| B_n$ acts as zero on $S_0$, $F_{\mathrm{bath}}^{(\alpha,\beta)}$ depends only on the electronic states $(\alpha,\beta)$ during $t_1, t_3$ and is completely independent of the ground-state vibrational indices $(m,n)$.

Pair each pathway $(m,n;\alpha,\beta)$ with $E_{g,n} - E_{g,m} = \hbar\omega_2 > 0$ (oscillating as $e^{+i\omega_2 t_2}$) against its transposed partner $(n,m;\alpha,\beta)$ (oscillating as $e^{-i\omega_2 t_2}$):
- **Initial thermal weight:** $p_n = Z_g^{-1}e^{-E_{g,n}/k_B T} = e^{-\hbar\omega_2/k_B T}\, p_m$.
- **Polarization tensor:** By Lemma 2.1 (and real dipole symmetry $\boldsymbol{\mu}_{gn,\alpha} = \boldsymbol{\mu}_{\alpha,gn}$), $W_{\mathbf{P}}(\boldsymbol{\mu}_{gn,\alpha},\boldsymbol{\mu}_{\alpha,gm},\boldsymbol{\mu}_{\beta,gn},\boldsymbol{\mu}_{gm,\beta}) = W_{\mathbf{P}}(\boldsymbol{\mu}_{gm,\alpha},\boldsymbol{\mu}_{\alpha,gn},\boldsymbol{\mu}_{\beta,gm},\boldsymbol{\mu}_{gn,\beta})$ identically.
- **Pulse spectral product:** For transform-limited pulses $E_1=E_2\in\mathbb{R}_+$ and $E_3=E_4\in\mathbb{R}_+$, $\mathcal{E}_{n,m;\alpha,\beta} = E_1(\omega_{\alpha,gn})E_1(\omega_{\alpha,gm})E_3(\omega_{\beta,gn})E_3(\omega_{\beta,gm}) = \mathcal{E}_{m,n;\alpha,\beta}$ identically.
- **Waiting-time evolution:** Hermiticity preservation of $\mathcal{L}_g$ implies $G_{nm,nm}(t_2) = G_{mn,mn}^*(t_2) = e^{-i\omega_2 t_2 - \gamma_{mn} t_2}$. Because the Fourier transform is referenced to $t_2 = 0$, the integral $\int w(t_2-t_0) e^{\mp i\omega_2 t_2} e^{\pm i\omega_2 t_2 - \gamma_{mn} t_2} dt_2 = \int w(t_2-t_0) e^{-\gamma_{mn} t_2} dt_2$ is identically equal (and strictly real) for $+\omega_2$ and $-\omega_2$!
- **2D Fourier shift:** The $(t_1,t_3)$ Fourier transform of $F_{\mathrm{bath}}^{(\alpha,\beta)}$ yields $\widehat{F}^{(\alpha,\beta)}(\omega_1 - \omega_{\alpha,gm}, t_2, \omega_3 - \omega_{\beta,gn})$ for $(m,n)$, and for $(n,m)$:
  $$\widehat{F}^{(\alpha,\beta)}(\omega_1 - \omega_{\alpha,gn}, t_2, \omega_3 - \omega_{\beta,gm}) = \widehat{F}^{(\alpha,\beta)}\!\big((\omega_1+\omega_2) - \omega_{\alpha,gm},\; t_2,\; (\omega_3-\omega_2) - \omega_{\beta,gn}\big)$$
  since $\omega_{\alpha,gn} = \omega_{\alpha,gm} - \omega_2$ and $\omega_{\beta,gm} = \omega_{\beta,gn} + \omega_2$.

Therefore, pointwise for every disorder realization $\delta\boldsymbol{\epsilon}$ and hence for the disorder-averaged ensemble,
$$\mathcal{B}_{\mathrm{R,GSB}}^{(\mathbf{P})}(\omega_1,\omega_3;-\omega_2\mid t_0) = e^{-\hbar\omega_2/k_B T}\,\mathcal{B}_{\mathrm{R,GSB}}^{(\mathbf{P})}(\omega_1+\omega_2,\omega_3-\omega_2;+\omega_2\mid t_0),$$
proving Claim 1 for Rephasing; the identical $(m\leftrightarrow n)$ swap in Non-Rephasing $R_4$ shifts $(\omega_1,\omega_3) \mapsto (\omega_1+\omega_2,\omega_3+\omega_2)$ and swaps $-\omega_2 \leftrightarrow +\omega_2$, proving the Non-Rephasing identity.

For Claim 2, include the vibrational optical-dephasing increment $\delta\gamma = \tfrac{1}{2}\gamma_v$ on $|g,1\rangle\langle\alpha|$ relative to $|g,0\rangle\langle\alpha|$: the $(0,1)$ pathway carries 2D Lorentzian $L_1(\Gamma,\omega_1)L_3(\Gamma+\delta\gamma,\omega_3)$ while the shifted $(1,0)$ pathway carries $L_1(\Gamma+\delta\gamma,\omega_1)L_3(\Gamma,\omega_3)$, where $L(\gamma,\omega) = (\gamma + i\omega)^{-1}$ satisfies $\int_{-\infty}^\infty |L(\gamma,\omega)|^2 d\omega = \pi/\gamma$ and $\int_{-\infty}^\infty L^*(\gamma_1,\omega)L(\gamma_2,\omega)d\omega = 2\pi/(\gamma_1+\gamma_2)$. Exact evaluation of the $L^2(\mathbb{R}^2)$ norm yields
$$\frac{\big\|L_1(\Gamma+\delta\gamma)L_3(\Gamma) - L_1(\Gamma)L_3(\Gamma+\delta\gamma)\big\|_{L^2}^2}{\big\|L_1(\Gamma+\delta\gamma)L_3(\Gamma)\big\|_{L^2}^2} = \frac{2\frac{\pi^2}{\Gamma(\Gamma+\delta\gamma)} - 2\left(\frac{2\pi}{2\Gamma+\delta\gamma}\right)^2}{\frac{\pi^2}{\Gamma(\Gamma+\delta\gamma)}} = \frac{2\,\delta\gamma^2}{(2\Gamma+\delta\gamma)^2}.$$
Taking the square root and applying the triangle inequality across pathways weighted by $e^{-\hbar\omega_2/k_B T}$ yields Claim 2. Claims 3 and 4 follow directly from evaluating $\Delta\mathcal{B}_{\mathrm{R}}^{(\mathbf{P})}$ on $R_2$ (SE) and $R_1^*$ (ESA). $\square$

---

## 4. Theorem 3: Static-Disorder Ensemble Dephasing, Vibronic Protection, and FMO Persistence at $77\text{ K}$ vs. $300\text{ K}$

### 4.1 Spectral-Density Resolution: Why Coarse-Grained Baths Overestimated Decoherence

A central source of disagreement in the FMO literature [1,2,3,5] stems from the zero-frequency Ohmic slope $J'(0) = \lim_{\omega\to 0^+} J(\omega)/\omega$ of the bath spectral density. Using the exact FMO microscopic spectral density $J_{\mathrm{FMO}}(\omega) = J_{\mathrm{AR}}(\omega) + J_L(\omega)$ [1,6,11] (Adolphs–Renger super-Ohmic protein continuum with $S_0 = 0.29, S_1=0.8, S_2=0.5, \Omega_1 = 0.069\text{ meV}, \Omega_2 = 0.24\text{ meV}$ plus all $62$ discrete intra-pigment BChl $a$ Lorentzian modes with $\gamma_k = (1\text{ ps})^{-1}$), exact quadrature yields:

| Spectral Density | $\lambda$ ($\text{cm}^{-1}$) | $J'(0)$ (Ohmic slope) | Physical Pure-Dephasing Regime |
|---|---|---|---|
| $J_{\mathrm{AR}}(\omega)$ ($S_0=0.29$, protein continuum) [1,6] | $22.70$ ($S_{\mathrm{AR}}=0.2900$) | $0.0000$ ($\propto \omega^5$) | Finite non-Markovian Debye–Waller plateau ($\operatorname{Re}g(\infty)=1.10$ at $77\text{ K}$, $4.07$ at $300\text{ K}$) |
| $J_L(\omega)$ (62 intra-pigment modes, $\gamma_k=1\text{ ps}^{-1}$) [1,11] | $209.33$ ($\sum s_k=0.319$) | $0.00739$ | Underdamped coherent vibronic modes; Markovian Redfield mis-converts them into fake decay |
| $J_{\mathrm{FMO}} = J_{\mathrm{AR}} + J_L$ (Model A total) [1] | $232.02$ | $0.00739$ | Structured non-perturbative FMO bath |
| $J_{\mathrm{AR}} + J_{\mathrm{Drude}}(\lambda_D=60,\gamma_D=100)$ (Model B) | $82.70$ (continuum) | $0.3820$ | Matches Duan *et al.* optical linewidths ($\tau_{\mathrm{opt}} = 126\text{ fs}$ at $77\text{ K}$, $48\text{ fs}$ at $300\text{ K}$) [2,5] |
| $J_{\mathrm{CG}}(\omega)$ (Duan *et al.* 2017 coarse-grained) [1,5] | $224.72$ | $0.4835$ | Dumps full $\sim 225\text{ cm}^{-1}$ into broad Ohmic/overdamped modes |

Treating the 62 sharp intra-pigment modes inside Markovian Redfield theory or coarse-graining them into $J_{\mathrm{CG}}$ inflates $J'(0)$ by $\sim 65\times$, destroying vibronically sustained coherences artificially [1]. Conversely, treating $J_{\mathrm{AR}}$ via pure Markovian Davies Lindblad ($J'_{\mathrm{AR}}(0)=0$) omits its finite-time non-Markovian Debye–Waller pure dephasing $\exp(-\kappa\operatorname{Re}g_{\mathrm{AR}}(t))$! Both effects must be treated accurately together, which we accomplish via **non-perturbative vibronic diagonalization of the intra-pigment modes coupled to TCL2-Strang propagation** of the exact non-Markovian $\operatorname{Re}g_{\mathrm{AR}}(t)$ plus vibronic Davies relaxation.

### 4.2 Theorem 3A (Universal Static-Disorder Ceiling on Purely Electronic Interexciton Coherence)

For a purely electronic interexciton coherence $|E_\alpha\rangle\langle E_\beta|$ with exciton eigenstates $|E_\alpha\rangle = \sum_n c_{\alpha n}|n\rangle$ under Gaussian site-energy disorder $\delta\epsilon_n \sim \mathcal{N}(0, \sigma_n^2)$ and uncorrelated local baths:
$$\left|\langle \rho_{\alpha\beta}(t_2)\rangle_{\mathrm{dis}}\right| = |\rho_{\alpha\beta}(0)|\,\exp\!\left[-\frac{\Gamma_\alpha(T)+\Gamma_\beta(T)}{2}\,t_2 - \kappa_{\alpha\beta}\operatorname{Re}g(t_2) - \frac{1}{2}\sigma_{\Delta_{\alpha\beta}}^2 t_2^2\right],$$
where the participation-difference factor $\kappa_{\alpha\beta}$ [3] and first-order gap-dispersion variance $\sigma_{\Delta_{\alpha\beta}}^2$ are
$$\kappa_{\alpha\beta} = \sum_{n=1}^N \big(|c_{\alpha n}|^2 - |c_{\beta n}|^2\big)^2, \qquad \sigma_{\Delta_{\alpha\beta}}^2 = \sum_{n=1}^N \big(|c_{\alpha n}|^2 - |c_{\beta n}|^2\big)^2 \sigma_n^2.$$
Thus static disorder alone imposes a temperature-independent Gaussian $1/e$ ensemble ceiling $\tau_{\mathrm{inh}}^{(\alpha\beta)} = \sqrt{2}/\sigma_{\Delta_{\alpha\beta}}$.

Evaluating the exact 7-site FMO Hamiltonian [1,6] with PDB 3ENI transition dipoles and FMO static disorder ($\mathrm{FWHM} = 90\text{ cm}^{-1}$ for sites $1,2,4\text{--}7$ and $54\text{ cm}^{-1}$ for site $3$ [5]), verified against $N = 10{,}000$ exact Monte Carlo diagonalizations:

| Exciton Pair $(\alpha,\beta)$ | $\Delta_{\alpha\beta}$ ($\text{cm}^{-1}$) | $\kappa_{\alpha\beta}$ | Overlap $\beta_{\alpha\beta}$ | $\sin^2\theta_{\alpha\beta}$ | $\sigma_{\Delta,\mathrm{1st}}$ ($\text{cm}^{-1}$) | $\sigma_{\Delta,\mathrm{MC}}$ ($\text{cm}^{-1}$) | $\tau_{\mathrm{inh}}$ ($1/e$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(1,2)$ (AR-2006) | $111.7$ | $0.516$ | $0.781$ | $0.978$ | $20.5$ | $19.0$ | **$394\text{ fs}$** |
| $(3,6)$ (AR-2006) | $212.5$ | $0.635$ | $0.815$ | $0.956$ | $30.4$ | $28.2$ | **$266\text{ fs}$** |
| $(2,5)$ (AR-2006) | $178.0$ | $0.337$ | $0.764$ | $0.943$ | $21.6$ | $23.3$ | **$323\text{ fs}$** |
| $(1,3)$ (AR-2006) | $185.1$ | $1.238$ | $0.233$ | $0.742$ | $35.6$ | $33.6$ | **$223\text{ fs}$** |
| $(2,4)$ (AR-2006) | $163.1$ | $0.675$ | $0.626$ | $0.766$ | $30.9$ | $24.1$ | **$312\text{ fs}$** |
| $(1,2)$ (Refined 2025 [1,12]) | $169.2$ | — | — | — | $15.0$ | $16.8$ | **$448\text{ fs}$** |

(The stronger bare electronic couplings of the refined 2025 Hamiltonian reflect the multi-mode Franck–Condon renormalization factor $e^{\sum_{k=1}^{62} s_k} = e^{0.319} = 1.376$ established by Caycedo-Soler *et al.* [12], shifting $\Delta_{12}$ closer to the $167\text{--}180\text{ cm}^{-1}$ vibrational band while still keeping the purely electronic static-disorder ceiling well below $1\text{ ps}$.)

Combining inhomogeneous dephasing with thermal bath pure dephasing and Redfield population relaxation across all three continuum models yields:

| Bath Model | $T$ | $\tau_{\mathrm{opt}}(E_1)$ | Pair $(1,2)$: $\tau_{\mathrm{hom}}$ / $\tau_{\mathrm{ens}}$ / Amp at $1\text{ ps}$ | Pair $(3,6)$: $\tau_{\mathrm{hom}}$ / $\tau_{\mathrm{ens}}$ / Amp at $1\text{ ps}$ |
|---|---:|---:|---|---|
| Model A: $J_{\mathrm{AR}}(S_0=0.29)$ | $77\text{ K}$ | $1482\text{ fs}$ | $317\text{ fs}$ / **$214\text{ fs}$** / $1.4\times 10^{-4}$ | $243\text{ fs}$ / **$156\text{ fs}$** / $3.4\times 10^{-8}$ |
| Model A: $J_{\mathrm{AR}}(S_0=0.29)$ | $300\text{ K}$ | $122\text{ fs}$ | $87\text{ fs}$ / **$84\text{ fs}$** / $1.7\times 10^{-7}$ | $93\text{ fs}$ / **$85\text{ fs}$** / $3.4\times 10^{-10}$ |
| Model B: $J_{\mathrm{AR}}+J_{\mathrm{Drude}}(60)$ | $77\text{ K}$ | $126\text{ fs}$ | $91\text{ fs}$ / **$87\text{ fs}$** / $8.7\times 10^{-9}$ | $80\text{ fs}$ / **$75\text{ fs}$** / $5.4\times 10^{-13}$ |
| Model B: $J_{\mathrm{AR}}+J_{\mathrm{Drude}}(60)$ | $300\text{ K}$ | $48\text{ fs}$ | $34\text{ fs}$ / **$33\text{ fs}$** / $2.1\times 10^{-23}$ | $39\text{ fs}$ / **$38\text{ fs}$** / $6.7\times 10^{-26}$ |
| Duan 2017: $J_{\mathrm{CG}}$ | $77\text{ K}$ | $91\text{ fs}$ | $60\text{ fs}$ / **$58\text{ fs}$** / $2.0\times 10^{-10}$ | $40\text{ fs}$ / **$39\text{ fs}$** / $3.6\times 10^{-17}$ |
| Duan 2017: $J_{\mathrm{CG}}$ | $300\text{ K}$ | $31\text{ fs}$ | $21\text{ fs}$ / **$21\text{ fs}$** / $1.5\times 10^{-30}$ | $21\text{ fs}$ / **$21\text{ fs}$** / $2.9\times 10^{-35}$ |

Notice how Model A at $77\text{ K}$ matches Thyrhaug *et al.*'s upper bound ($\le 240\text{ fs}$ [4]) while Model B matches Duan *et al.*'s experimental optical and interexciton coherence decay times ($147\text{ fs}$ and $81\pm 26\text{ fs}$ at $80\text{ K}$ [2]; $60\text{ fs}$ at $295\text{ K}$ [5]). **In every model, purely electronic ensemble coherence vanishes below $1.5\times 10^{-4}$ by $t_2 = 1\text{ ps}$ at both $77\text{ K}$ and $300\text{ K}$.**

### 4.3 Theorem 3B (Exact Vibronic $x$ vs. $x^2$ Protection Law and Full Vibronic Liouville Persistence)

Now consider a vibronically mixed excited-state coherence $|\tilde{E}_-, 1_-\rangle\langle\tilde{E}_-, 0_-|$, where $|\tilde{E}_-, 1_-\rangle = \cos\phi\,|E_-, 1_-\rangle + \sin\phi\,|E_+, 0_-\rangle$ has electronic mixing weight $x \equiv \sin^2\phi \in [0, \tfrac{1}{2}]$. Let $P_n^{(\alpha)} = \langle\alpha|(|n\rangle\langle n|\otimes \mathbb{I}_v)|\alpha\rangle$ be the electronic site-$n$ probability. Then:
$$P_n^{(\tilde{1})} - P_n^{(\tilde{0})} = \big(\cos^2\phi\,|c_{-,n}|^2 + \sin^2\phi\,|c_{+,n}|^2\big) - |c_{-,n}|^2 = x\,\big(|c_{+,n}|^2 - |c_{-,n}|^2\big).$$
Consequently:
1. **Cross-polarized excited-state signal scales linearly in $x$:** $|\boldsymbol{\mu}_{g0\to\tilde{0}}\times\boldsymbol{\mu}_{g0\to\tilde{1}}|^2 \approx x\,|\boldsymbol{\mu}_-\times\boldsymbol{\mu}_+|^2$.
2. **Both static-disorder variance AND bath pure-dephasing scale quadratically in $x$ ($x^2 = \sin^4\phi$):**
   $$\sigma_{\Delta\tilde{E}}^2 = x^2\,\sigma_{\Delta_{\mathrm{el}}}^2, \qquad \tilde{\kappa}_{\mathrm{vib\text{-}ex}} = x^2\,\kappa_{\mathrm{el}}.$$
3. **Homogeneous relaxation floor:** Because both ket and bra occupy the electronic excited state $S_1$, the vibronic coherence still decays via vibrational relaxation plus thermal population escape from $|E_-\rangle$ and the admixed $|E_+\rangle$:
   $$\tilde{\Gamma}_{\mathrm{vib\text{-}ex}}(T) = \frac{1}{2}\gamma_v + \left(1 - \frac{x}{2}\right)\Gamma_{E_-}(T) + \frac{x}{2}\Gamma_{E_+}(T) + x^2\kappa_{\mathrm{el}}\gamma_{\mathrm{pure}}(T).$$

This single equation explains the entire temperature and frequency hierarchy observed in our exact TCL2-Strang vibronic Liouville simulations of the FMO BChl 3–4 dimer ($\Delta = 153.5\text{ cm}^{-1}$, two explicit local vibrational modes per dimer, exact displaced vibrational damping $\gamma_v = 1\text{ ps}^{-1}$, non-Markovian Debye–Waller $\operatorname{Re}g_{\mathrm{AR}}(t)$, $N_{\mathrm{dis}} = 50$ disorder realizations with $\sigma_3 = 22.9\text{ cm}^{-1}, \sigma_4 = 38.2\text{ cm}^{-1}$; trace error $< 5\times 10^{-15}$, minimum eigenvalue $> -4\times 10^{-17}$):

| Vibronic Mode Config | Bath Model | $T$ | Single-Complex Late/Early AC-RMS | Ensemble (Disordered) Late/Early AC-RMS | Late $[0.5,1.5]\text{ ps}$ Peak Freq |
|---|---|---:|---:|---:|---:|
| Pure electronic ($s=0$) | Model A ($J_{\mathrm{AR}}$) | $77\text{ K}$ | $0.1384$ | $0.0278$ | $-166\text{ cm}^{-1}$ |
| Pure electronic ($s=0$) | Model A ($J_{\mathrm{AR}}$) | $300\text{ K}$ | $0.0023$ | **$0.0006$** | $0\text{ cm}^{-1}$ |
| Pure electronic ($s=0$) | Model B ($J_{\mathrm{AR}}+\mathrm{Dr}60$) | $77\text{ K}$ | $0.0000$ | **$0.0001$** | $0\text{ cm}^{-1}$ |
| Pure electronic ($s=0$) | Model B ($J_{\mathrm{AR}}+\mathrm{Dr}60$) | $300\text{ K}$ | $0.0000$ | **$0.0000$** | $0\text{ cm}^{-1}$ |
| **Resonant $180\text{ cm}^{-1}$ ($s=0.041$)** | **Model A ($J_{\mathrm{AR}}$)** | **$77\text{ K}$** | $0.1604$ | **$0.0708$ ($7.08\%$)** | $-199\text{ cm}^{-1}$ |
| **Resonant $180\text{ cm}^{-1}$ ($s=0.041$)** | **Model A ($J_{\mathrm{AR}}$)** | **$300\text{ K}$** | $0.0060$ | **$0.0039$ ($0.39\%$)** | $-199\text{ cm}^{-1}$ |
| **Resonant $180\text{ cm}^{-1}$ ($s=0.041$)** | **Model B ($J_{\mathrm{AR}}+\mathrm{Dr}60$)** | **$77\text{ K}$** | $0.0253$ | **$0.0224$ ($2.24\%$)** | $-199\text{ cm}^{-1}$ |
| **Resonant $180\text{ cm}^{-1}$ ($s=0.041$)** | **Model B ($J_{\mathrm{AR}}+\mathrm{Dr}60$)** | **$300\text{ K}$** | $0.0002$ | **$0.0001$ ($0.01\%$)** | $-199\text{ cm}^{-1}$ |
| **High-freq $770\text{ cm}^{-1}$ ($s=0.018$)** | **Model A ($J_{\mathrm{AR}}$)** | **$77\text{ K}$** | $0.1394$ | **$0.0304$ ($3.04\%$)** | $-763\text{ cm}^{-1}$ |
| **High-freq $770\text{ cm}^{-1}$ ($s=0.018$)** | **Model A ($J_{\mathrm{AR}}$)** | **$300\text{ K}$** | $0.0030$ | **$0.0030$ ($0.30\%$)** | $-763\text{ cm}^{-1}$ |
| **High-freq $770\text{ cm}^{-1}$ ($s=0.018$)** | **Model B ($J_{\mathrm{AR}}+\mathrm{Dr}60$)** | **$77\text{ K}$** | $0.0180$ | **$0.0159$ ($1.59\%$)** | $-763\text{ cm}^{-1}$ |
| **High-freq $770\text{ cm}^{-1}$ ($s=0.018$)** | **Model B ($J_{\mathrm{AR}}+\mathrm{Dr}60$)** | **$300\text{ K}$** | $0.0021$ | **$0.0013$ ($0.13\%$)** | $-763\text{ cm}^{-1}$ |

**Conditional Model-Level Persistence Summary (BChl 3–4 Dimer, $\gamma_v = 1\text{ ps}^{-1}$):**
- Within the BChl 3–4 vibronic dimer model at **$77\text{ K}$**, because $\Gamma_{E_1}(77\text{ K}) \approx (2.5\text{ ps})^{-1}$ is Boltzmann-suppressed, simulated vibronically mixed excited-state coherence persists on the picosecond scale (`7.08%` in Model A vs `2.24%` in Model B at $\gamma_v=1\text{ ps}^{-1}, s=0.041$—a $\sim 3\times$ bath-model drop—and `1.59%–3.04%` at $770\text{ cm}^{-1}$), contrasting with the fast purely-electronic decay ($\le 240\text{ fs}$) reported experimentally by Thyrhaug *et al.* [4] and Duan *et al.* [2]. Because this value depends quantitatively on the assumed dimer truncation, bath spectral density, vibrational damping $\gamma_v$, and Huang–Rhys factor $s$, we report the explicit $77\text{ K}$ parameter sensitivity sweep (Suite 3C) below:

| Parameter Choice ($\omega_v = 180\text{ cm}^{-1}$, $N_{\mathrm{dis}}=50$, $77\text{ K}$) | Model A (`J_AR`) Single / Ens L/E | Model B (`J_AR+Dr60`) Single / Ens L/E | Ens Peak Freq |
|---|---:|---:|---:|
| $\gamma_v = 0.5\text{ ps}^{-1},\; s = 0.041$ | $0.1777$ / **$0.0813$** | $0.0287$ / **$0.0257$** | $-199\text{ cm}^{-1}$ |
| $\gamma_v = 1.0\text{ ps}^{-1},\; s = 0.041$ (baseline) | $0.1604$ / **$0.0708$** | $0.0253$ / **$0.0224$** | $-199\text{ cm}^{-1}$ |
| $\gamma_v = 2.0\text{ ps}^{-1},\; s = 0.041$ | $0.1341$ / **$0.0557$** | $0.0199$ / **$0.0172$** | $-199\text{ cm}^{-1}$ |
| $\gamma_v = 1.0\text{ ps}^{-1},\; s = 0.020$ | $0.1352$ / **$0.0650$** | $0.0354$ / **$0.0261$** | $-199\text{ cm}^{-1}$ |
| $\gamma_v = 1.0\text{ ps}^{-1},\; s = 0.080$ | $0.1810$ / **$0.0781$** | $0.0198$ / **$0.0196$** | $-199\text{ cm}^{-1}$ |

- At **$300\text{ K}$**, thermal upward excitation out of $|E_1\rangle$ ($\Gamma_{E_1}^{-1} \approx 140\text{–}240\text{ fs}$) plus strong Debye–Waller / Drude pure dephasing suppresses the resonant $180\text{ cm}^{-1}$ vibronic tail to $0.39\%$ (Model A) or $0.01\%$ (Model B), while high-frequency weakly-mixed modes ($770\text{ cm}^{-1}$, $x \approx 0.014$, $x^2 \approx 2\times 10^{-4}$) retain sub-percent static-disorder immunity (`Single = 0.0030`, `Ens = 0.0030` in Model A; `0.0013` in Model B).
- **Comparison and Scope Relative to Full 7-Site Non-Perturbative Simulations (Lorenzoni *et al.*, `arXiv:2503.17282` [1]):** We do not reproduce full 7-site non-perturbative multi-mode tensor-network / T-TEDOPA simulations here or fit measured experimental 2DES datasets. Qualitatively, our BChl 3–4 TCL2–Strang dimer captures the physical dichotomy emphasized by Ref. [1] and Refs. [2–5] (Boltzmann-protected $77\text{ K}$ vibronic tails vs. rapid $300\text{ K}$ decay of low-frequency coherence alongside weak high-frequency vibronic tails), while omitting multi-pathway 7-site funneling, simultaneous multi-mode vibronic mixing beyond a single active mode per simulation, and non-perturbative bath memory beyond TCL2–Strang. Quantitative predictions for intact 7-site FMO therefore remain conditional on these dimer and TCL2 modeling choices.

---

## 5. Theorem 4: Quantitative Identifiability, Statistical Certifiability, and Blind 3D 2DES Verification

### 5.1 Bias-Corrected Polarization–KMS Discriminator and Cramér–Rao Lower Bound

Suppose a 2DES experiment acquires noisy complex rephasing spectra $\tilde{S}_{\mathrm{R,obs}}^{\mathrm{CS}}(\omega_1, t_2, \omega_3) = \tilde{S}_{\mathrm{R,true}}^{\mathrm{CS}} + \eta$, with i.i.d. circular complex Gaussian pixel noise $\eta \sim \mathcal{CN}(0, \sigma_t^2)$ over $N_{\mathrm{pix}}$ interior frequency pixels $(\omega_1,\omega_3)$ in the shifted domain. Applying the normalized 4-term Blackman–Harris window $w$ ($\sum_k w_k = 1$, $c_w = \sum_k w_k^2$) yields beating-map noise variance $\sigma_B^2 = c_w \sigma_t^2$ and KMS-residual noise variance
$$\sigma_{\Delta}^2 = \big(1 + e^{-2\hbar\omega_2 / k_B T}\big)\,\sigma_B^2$$
(since $+\omega_2$ and $-\omega_2$ Fourier components are orthogonal).

Under the **null hypothesis $H_0$** (zero excited-state coherence in the late window $t_2 \in [t_a, t_b]$, with arbitrary nonadiabatically leaked GSB beats), Theorem 2 guarantees that the deterministic GSB leakage norm is bounded by $b_{\max} = \varepsilon_{\mathrm{KMS}}(\omega_2, T)\,\|\mathcal{B}_{\mathrm{R}}^{\mathrm{CS}}(\cdot;+\omega_2\mid t_0)\|_{L^2}$. By the triangle inequality and $\chi^2_{2N_{\mathrm{pix}}}$ tail concentration, a **bias-corrected $5\sigma$ rejection threshold** is
$$\big\|\Delta\mathcal{B}_{\mathrm{R,obs}}^{\mathrm{CS}}(\cdot;\omega_2\mid t_0)\big\|_{L^2} \;>\; \widehat{b}_{\max} + \sqrt{N_{\mathrm{pix}} + 5\sqrt{N_{\mathrm{pix}}}}\,\sigma_{\Delta},$$
where $\widehat{b}_{\max} = \varepsilon_{\mathrm{KMS}}(\omega_2, T)\,\|\mathcal{B}_{\mathrm{R,obs}}^{\mathrm{CS}}(\cdot;+\omega_2\mid t_0)\|_{L^2}$.

For **matched-filter detection** against a normalized microscopic excited-state template $\mathbf{u}$ ($\|\mathbf{u}\|_{L^2}=1$), the minimum early-time cross-polarized matched-filter SNR required to certify a late-window excited-state beat with late-to-early KMS amplitude ratio $\rho_{\mathrm{LE}} = \|\Delta\mathcal{B}_{\mathrm{R,exc}}^{\mathrm{CS}}(\text{late})\| / \|\mathcal{B}_{\mathrm{R,exc}}^{\mathrm{CS}}(\text{early})\|$ at $5\sigma$ is
$$\mathrm{SNR}_{\min} = \frac{5\sqrt{1 + e^{-2\hbar\omega_2/k_B T}}}{\rho_{\mathrm{LE}}}.$$
Given sliding-window amplitude estimates $\widehat{A}(t_k) = A_0 e^{-t_k/\tau_{\mathrm{exc}}} + \nu_k$ ($\nu_k \sim \mathcal{CN}(0, \sigma_{\mathrm{mf}}^2)$) across waiting times $\{t_k\}$, the Fisher information for the excited-state coherence lifetime $\tau_{\mathrm{exc}}$ yields the **Cramér–Rao lower bound (CRLB)**:
$$\frac{\mathrm{Std}(\hat{\tau}_{\mathrm{exc}})}{\tau_{\mathrm{exc}}} \;\ge\; \frac{1}{\tau_{\mathrm{exc}}\sqrt{\mathcal{I}(\tau_{\mathrm{exc}})}}, \qquad \mathcal{I}(\tau_{\mathrm{exc}}) = \frac{2}{\sigma_{\mathrm{mf}}^2}\sum_k \left(\frac{A_0 t_k}{\tau_{\mathrm{exc}}^2}\right)^{\!2} e^{-2 t_k/\tau_{\mathrm{exc}}}.$$

### 5.2 Full Time-Domain 3D 2DES Separation and Blind Recovery Results

We implemented the full microscopic time-domain 3D 2DES response ($g \oplus S_1 \oplus S_2$, Rephasing $R_3, R_2, R_1^*$ and Non-Rephasing $R_4, R_5, R_6$) using exact 3-component Binet–Cauchy factorization for $\mathbf{P}_{\mathrm{CS}}$ (verified against direct 4-index orientational summation to relative error $4.81\times 10^{-15}$) and exact TCL2-Strang propagation over $t_2 \in [0, 1.5]\text{ ps}$ averaged over $N_{\mathrm{dis}} = 25$ static-disorder realizations of the FMO BChl 3–4 vibronic dimer ($\omega_v = 180\text{ cm}^{-1}, s = 0.041$, Model A):

| Metric ($t_2 \in [0.5, 1.5]\text{ ps}$, $\omega_2 = 180\text{ cm}^{-1}$) | $T = 77\text{ K}$ ($\Gamma_{\mathrm{opt}} = 35\text{ cm}^{-1}$) | $T = 300\text{ K}$ ($\Gamma_{\mathrm{opt}} = 85\text{ cm}^{-1}$) |
|---|---:|---:|
| Exact ($\delta\gamma=0$) Rephasing KMS residual / $\|\mathcal{B}_{\mathrm{R,GSB}}^{\mathrm{CS}}(+\omega_2)\|$ | $9.02\times 10^{-6}$ (BH floor) | $3.61\times 10^{-5}$ (BH floor) |
| Exact ($\delta\gamma=0$) Non-Rephasing KMS residual / $\|\mathcal{B}_{\mathrm{NR,GSB}}^{\mathrm{CS}}(-\omega_2)\|$ | $5.20\times 10^{-6}$ (BH floor) | $3.17\times 10^{-5}$ (BH floor) |
| $\mathbf{P}_{\mathrm{CS}}$ alone GSB suppression ($\|\mathrm{GSB}_{\mathrm{PAR}}\| / \|\mathrm{GSB}_{\mathrm{CS}}\|$) | $110.3\times$ | $25.6\times$ |
| **Total $\mathbf{P}_{\mathrm{CS}}+\text{KMS}$ GSB suppression ($\delta\gamma = \tfrac{1}{2}\gamma_v$)** | **$109{,}934\times$** | **$4{,}084\times$** |
| Observed $\|\Delta\mathcal{B}_{\mathrm{R,GSB}}^{\mathrm{CS}}\| / \|\mathcal{B}_{\mathrm{R,GSB}}^{\mathrm{CS}}(+\omega_2)\|$ vs. analytical bound $\varepsilon_{\mathrm{KMS}}$ | $1.003\times 10^{-3} \le 1.789\times 10^{-3}$ | $6.265\times 10^{-3} \le 9.171\times 10^{-3}$ |
| **Excited-to-GSB-Leakage Ratio $\|\Delta\mathcal{B}_{\mathrm{R,exc}}^{\mathrm{CS}}\| / \|\Delta\mathcal{B}_{\mathrm{R,GSB}}^{\mathrm{CS}}\|$** | **$38{,}974\times$** | **$139.5\times$** |
| Upper-left ESA window ($\omega_3 > 12550, \omega_1 < 12350\text{ cm}^{-1}$) EXC/GSB | $943.8\times$ | $3.6\times$ |
| Negative Control $H_0$ FPR ($100$ noisy trials): Naive $\mathbf{P}_{\mathrm{CS}}$ alone | **$100/100$ (FAILS)** | **$100/100$ (FAILS)** |
| Negative Control $H_0$ FPR ($100$ noisy trials): **Bias-Corrected KMS–CS** | **$0/100$ ($0\%$ FPR)** | **$0/100$ ($0\%$ FPR)** |
| **Blind sliding-window excited-state lifetime recovery** ($\tau_{\mathrm{true}}$ vs. $\hat{\tau}_{\mathrm{rec}}$) | **$1326\text{ fs}$ vs. $1325\text{ fs}$ ($0.1\%$ err)** | **$305\text{ fs}$ vs. $305\text{ fs}$ ($0.1\%$ err)** |
| Cramér–Rao relative std bound $\mathrm{Std}(\hat{\tau})/\tau$ (at test SNR) | $\ge 0.39\%$ ($\mathrm{SNR}=200$) | $\ge 0.24\%$ ($\mathrm{SNR}=1000$) |
| Matched-filter $5\sigma$ minimum early-time $\mathrm{SNR}_{\min}$ (Model A, $180\text{ cm}^{-1}$) | **$11.6$** | **$257.0$** |

(Under strong-continuum Model B, scaling $\mathrm{SNR}_{\min}$ by the Suite 3 amplitude ratios raises the $5\sigma$ threshold to $\mathrm{SNR}_{\min} \approx 37$ at $77\text{ K}$ for $180\text{ cm}^{-1}$, $\approx 10^3$ at $300\text{ K}$ for $770\text{ cm}^{-1}$, and $\approx 10^4$ at $300\text{ K}$ for $180\text{ cm}^{-1}$.)

---

## 6. Summary of Independent Verification (`verify_all.py`)

All symbolic theorems and microscopic FMO numerical results above are independently verified by the deterministic Python suite `verify_all.py` (executed with `python3 -u -W error -B verify_all.py`, zero warnings, zero failures, verbatim stdout recorded in `verification_output.txt`):
- **Suite 1 (SymPy):** Machine-verified proofs of Theorem 1.1, Corollary 1.1, Proposition 1.2, Lemma 2.1, Theorem 2.2 ($L^2$ linewidth bound), and Theorem 3.2 ($x$ vs. $x^2$ vibronic protection).
- **Suite 2 (7-Site FMO & Static-Disorder MC):** Exact quadrature of $J_{\mathrm{AR}}$, 62-mode $J_L$, $J_{\mathrm{Drude}}$, and $J_{\mathrm{CG}}$; exact diagonalization and $N=10{,}000$ Monte Carlo static-disorder sampling of the Adolphs–Renger 2006 and refined 2025 7-site FMO Hamiltonians confirming Theorem 3A.
- **Suite 3 (TCL2-Strang Vibronic Liouville Dynamics + 77 K Sensitivity Sweep):** Physicality verification ($\max|\operatorname{Tr}\rho-1| = 4.22\times 10^{-15}$, Hermiticity error $2.38\times 10^{-16}$, $\min\lambda(\rho) = -2.94\times 10^{-17}$), disorder-averaged ($N_{\mathrm{dis}} = 50$) persistence hierarchy for $s=0$, $180\text{ cm}^{-1}$, and $770\text{ cm}^{-1}$ under Models A & B at $77\text{ K}$ and $300\text{ K}$, plus Suite 3C $77\text{ K}$ sensitivity sweeps over $\gamma_{\mathrm{vib}} \in \{0.5, 1.0, 2.0\}\text{ ps}^{-1}$ and $s \in \{0.02, 0.041, 0.08\}$.
- **Suite 4 (Simulated Time-Domain 3D 2DES — Factorized Cumulant/Lorentzian Model):** $g \oplus S_1 \oplus S_2$ Rephasing and Non-Rephasing spectra verifying 3-component Binet–Cauchy factorization ($4.81\times 10^{-15}$ error), exact KMS cancellation strictly under Hypotheses `(H1)–(H4)` with `include_vib_lw=False`, the Markovian $L^2$ residual upper bound with `include_vib_lw=True` ($109{,}934\times$ at $77\text{ K}$ / $4{,}084\times$ at $300\text{ K}$ GSB suppression), and ESA-window isolation.
- **Suite 5 (Negative Control, Blind Recovery & CRLB):** $0/100$ false positives under strong leaked nonadiabatic GSB (vs. $100/100$ for naive $\mathbf{P}_{\mathrm{CS}}$), $0.1\%$ blind lifetime recovery error at both $77\text{ K}$ ($1325\text{ fs}$) and $300\text{ K}$ ($305\text{ fs}$), and exact CRLB / $\mathrm{SNR}_{\min}$ verification.

---

## 7. Verified References

1. N. Lorenzoni, T. Lacroix, J. Lim, D. Tamascelli, S. F. Huelga, and M. B. Plenio, *Full Microscopic Simulations Uncover Persistent Quantum Effects in Primary Photosynthesis*, arXiv:2503.17282 (2025).
2. H.-G. Duan, A. Jha, L. Chen, V. Tiwari, R. J. Cogdell, K. Ashraf, V. I. Prokhorenko, M. Thorwart, and R. J. D. Miller, *Quantum coherent energy transport in the Fenna–Matthews–Olson complex at low temperature*, Proc. Natl. Acad. Sci. U.S.A. **119**, e2212630119 (2022), doi:10.1073/pnas.2212630119 (PMC9894199).
3. J. Cao, R. J. Cogdell, D. F. Coker, H.-G. Duan, J. Hauer, U. Kleinekathöfer, T. L. C. Jansen, T. Mančal, R. J. D. Miller, J. P. Ogilvie, V. I. Prokhorenko, T. Renger, H.-S. Tan, R. Tempelaar, M. Thorwart, E. Thyrhaug, S. Westenhoff, and D. Zigmantas, *Quantum biology revisited*, Sci. Adv. **6**, eaaz4888 (2020), doi:10.1126/sciadv.aaz4888 (PMC7124948).
4. E. Thyrhaug, R. Tempelaar, M. J. P. Alcocer, K. Žídek, D. Bína, J. Knoester, T. L. C. Jansen, and D. Zigmantas, *Identification and characterization of diverse coherences in the Fenna–Matthews–Olson complex*, Nat. Chem. **10**, 780–786 (2018), doi:10.1038/s41557-018-0060-5.
5. H.-G. Duan, V. I. Prokhorenko, R. J. Cogdell, K. Ashraf, A. L. Stevens, M. Thorwart, and R. J. D. Miller, *Nature does not rely on long-lived electronic quantum coherence for photosynthetic energy transfer*, Proc. Natl. Acad. Sci. U.S.A. **114**, 8493–8498 (2017), doi:10.1073/pnas.1702261114 (PMC5559008).
6. J. Adolphs and T. Renger, *How proteins trigger excitation energy transfer in the FMO complex of green sulfur bacteria*, Biophys. J. **91**, 2778–2797 (2006), doi:10.1529/biophysj.105.079483 (PMC1578489).
7. V. Tiwari, W. K. Peters, and D. M. Jonas, *Electronic resonance with anticorrelated pigment vibrations drives photosynthetic energy transfer outside the adiabatic framework*, Proc. Natl. Acad. Sci. U.S.A. **110**, 1203–1208 (2013), doi:10.1073/pnas.1211157110 (PMC3557059).
8. R. M. Hochstrasser, *Two-dimensional IR-spectroscopy: polarization anisotropy effects*, Chem. Phys. **266**, 273–284 (2001), doi:10.1016/S0301-0104(01)00232-4.
9. E. L. Read, G. S. Engel, T. R. Calhoun, T. Mančal, T. K. Ahn, R. E. Blankenship, and G. R. Fleming, *Cross-peak-specific two-dimensional electronic spectroscopy*, Proc. Natl. Acad. Sci. U.S.A. **104**, 14203–14208 (2007), doi:10.1073/pnas.0701201104 (PMC1964816).
10. M. B. Plenio, J. Almeida, and S. F. Huelga, *Origin of long-lived oscillations in 2D-spectra of a quantum vibronic model: Electronic versus vibrational coherence*, J. Chem. Phys. **139**, 235102 (2013), doi:10.1063/1.4846275.
11. M. Rätsep and A. Freiberg, *Electron–phonon and vibronic couplings in the FMO bacteriochlorophyll a antenna complex studied by difference fluorescence line narrowing*, J. Lumin. **127**, 251–259 (2007), doi:10.1016/j.jlumin.2007.02.053.
12. F. Caycedo-Soler, A. Mattioni, J. Lim, T. Renger, S. F. Huelga, and M. B. Plenio, *Exact simulation of pigment-protein complexes unveils vibronic renormalization of electronic parameters in ultrafast spectroscopy*, Nat. Commun. **13**, 2912 (2022), doi:10.1038/s41467-022-30565-4 (PMC9133012).
13. J. Lim, C. M. Bösen, A. D. Somoza, C. P. Koch, M. B. Plenio, and S. F. Huelga, *Multicolor quantum control for suppressing ground state coherences in two-dimensional electronic spectroscopy*, Phys. Rev. Lett. **123**, 233201 (2019), doi:10.1103/PhysRevLett.123.233201.
14. S.-H. Yeh, R. D. Hoehn, M. A. Allodi, G. S. Engel, and S. Kais, *Elucidation of near-resonance vibronic coherence lifetimes by nonadiabatic electronic-vibrational state character mixing*, Proc. Natl. Acad. Sci. U.S.A. **116**, 18263–18268 (2019), doi:10.1073/pnas.1701390115 (PMC6744865).
15. D. M. Jonas, *Two-dimensional femtosecond spectroscopy*, Annu. Rev. Phys. Chem. **54**, 425–463 (2003), doi:10.1146/annurev.physchem.54.011002.103907.
16. T. Brixner, T. Mančal, I. V. Stiopkin, and G. R. Fleming, *Phase-stabilized two-dimensional electronic spectroscopy*, J. Chem. Phys. **121**, 4221–4236 (2004), doi:10.1063/1.1776112.
