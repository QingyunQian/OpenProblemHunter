# Partial Answer: Zero-Point and Thermal Contributions to Ground-State Chemical Free-Energy Shifts Under Collective Vibrational Strong Coupling (PC-004757)

## Executive Summary

We present a **model-based partial answer** to **PC-004757** within standard equilibrium Pauli–Fierz / Hopfield and local continuum Casimir–Lifshitz point-dipole thermodynamics. We develop a gauge-invariant statistical-mechanical framework that unifies single-mode Pauli–Fierz cavity benchmarks with three-dimensional (3D) multimode Fabry–Pérot cavities (via macroscopic Casimir–Lifshitz–Matsubara theory and microscopic Casimir–Polder dyadic Green tensors) for ground-state chemical reactions at fixed molecular density $n = N/V$, while explicitly demarcating where weak-coupling or continuum point-dipole model assumptions break down.

We evaluate the framework explicitly on:
1. the benchmark gas-phase nucleophilic substitution ($\mathrm{S_N2}$) reaction of Sun and Ribeiro [1],
   $$\mathrm{C_2H_5Br} + \mathrm{Cl^-} \rightleftharpoons \mathrm{C_2H_5Cl} + \mathrm{Br^-},$$
   using all four IR-active vibrational modes from Ref. [1] ($\mathrm{C_2H_5Br}$: C–Br stretch $583\text{ cm}^{-1}$, C–C stretch $964\text{ cm}^{-1}$; $\mathrm{C_2H_5Cl}$: C–Cl stretch $677\text{ cm}^{-1}$, C–C stretch $974\text{ cm}^{-1}$),
2. a condensed-phase strong-IR benchmark reaction ($\tilde\nu_v = 1700\text{ cm}^{-1}$, background permittivity $\varepsilon_{\mathrm{bg}} = 2.0$, $n = 5\text{ M}$, collective coupling $\eta = \Omega_R/\omega_v = 0.15$, $|\Delta_r \alpha_{\mathrm{vib}}(0)|/\epsilon_0 = 30\,\text{\AA}^3$), and
3. strongly anharmonic $N$-molecule quartic ensembles and an asymmetric double-well isomerization reaction $R \rightleftharpoons P$ with nonlinear dipole moment $\mu(q)$, solved by exact diagonalization (ED).

### Summary of Main Theorems and Quantitative Conclusions

1. **Exact Single-Mode Benchmark & Universal Matsubara Unification (Theorem 1):**
   In the gauge-invariant single-mode Pauli–Fierz / Hopfield Hamiltonian (including the diamagnetic $A^2$ or dipole self-energy $P^2$ term), the exact polariton sum and splitting identities $\omega_+ + \omega_- = \sqrt{(\omega_F + \omega_c)^2 + \Omega^2}$ and $\omega_+ \omega_- = \omega_F \omega_c$ yield an exact multi-species Matsubara formula for the per-reaction free-energy shift $\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{1m}}(T) = \sum_F \tilde\nu_F \Delta\mu_F^{\mathrm{1m}}(T)$:
   $$\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{1m}}(T) = \frac{k_B T}{V}\sum_{m=1}^\infty \frac{\xi_m^2}{\varepsilon(i\xi_m)\xi_m^2 + \omega_c^2}\,\frac{\Delta_r\alpha_{\mathrm{vib}}(i\xi_m)}{\epsilon_0}, \qquad \xi_m = \frac{2\pi m k_B T}{\hbar}.$$
   By Karamata's majorization inequality, for every single-species coupling we have strictly $\Delta\mu_{F,T=0}^{\mathrm{1m}} > 0$, $\Delta\mu_{F,\mathrm{th}}^{\mathrm{1m}}(T) < 0$, and $0 < \Delta\mu_{F,\mathrm{Q}}^{\mathrm{1m}}(T) < \Delta\mu_{F,T=0}^{\mathrm{1m}}$ for all $T > 0$ and all couplings $\Omega > 0$. In the weak-coupling resonant limit ($\omega_c = \omega_F$, $\eta \to 0$), the thermal reduction factor takes the exact closed form
   $$\Phi_1(x_T) \equiv \frac{\Delta\mu_{\mathrm{Q}}^{\mathrm{1m}}(T)}{\Delta\mu_{T=0}^{\mathrm{1m}}} = \coth\!\left(\frac{x_T}{2}\right) - \frac{x_T}{2\sinh^2(x_T/2)}, \qquad x_T \equiv \frac{\hbar\omega_F}{k_B T},$$
   decaying as $\Phi_1(x_T) = x_T/3 - x_T^3/90 + O(x_T^5)$ at high temperature (corresponding to $\Delta F_{\mathrm{Q}}^{\mathrm{1m}} \sim \hbar^2\Omega^2/(24 k_B T)$ for harmonic vibrations, vs. $O(T^{-2})$ for two-level dipoles [5]). At fixed molecular density $n = N/V$, the per-molecule shift scales as $O(1/N)$ and vanishes in the thermodynamic limit $N \to \infty$.

2. **Exact Role of Electromagnetic Vacuum Fluctuations & Gauge-Invariance Pitfall (Theorem 2):**
   To isolate electromagnetic zero-point fluctuations (EM ZPF) while preserving both the exact quantum molecular Hamiltonian $\hat H_{\mathrm{mol}}$ (including molecular vibrational ZPE) and the exact calibrated linear cavity response ($\omega_\pm$, $\Omega_R$, and Fresnel dispersion $D_{p,s}(q,\omega) = 0$), we analyze the gauge-invariant classical-field limit **M1** ($\hbar_{\mathrm{EM}} \to 0$ at fixed $\hbar_{\mathrm{mol}} = \hbar$ in minimal coupling, matching the semiclassical Maxwell–matter equilibrium of DFTB+Maxwell [2]):
   - In any single-mode cavity (harmonic **or** arbitrarily anharmonic $\hat H_{\mathrm{mol}}$), the unitary shift $\hat U(\mathbf{A}) = \exp(\frac{i}{\hbar}\mathbf{A}\cdot\hat{\boldsymbol{\mu}}_{\mathrm{tot}})$ decouples the classical transverse field identically, proving **$\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{M1,1m}}(T) \equiv 0$** at all $T$.
   - In a 3D multimode Fabry–Pérot cavity, **M1** projects onto the classical $m = 0$ Matsubara term $\Delta\Delta F_{\mathrm{rxn}}^{(m=0)}(L, T)$, which vanishes **identically** ($\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{M1,FP}} \equiv 0$) for all metallic mirrors (perfect electrical conductor [PEC], Drude gold, and IR-plasmonic Drude mirrors), while yielding a purely classical $O(k_B T/L^3)$ static image-screening shift for finite-permittivity dielectric mirrors.
   - **Gauge pitfall:** Naively taking the classical-field limit $\hbar_{\mathrm{EM}} \to 0$ in the dipole (Power–Zienau–Woolley) gauge without transforming back to minimal coupling breaks gauge invariance and leaves an unscreened dipole self-energy artifact $\frac{\hbar}{2}(\sqrt{\omega_0^2+\Omega^2}-\omega_0) > \Delta F_{\mathrm{Q}}^{\mathrm{1m}}(0)$, exceeding the true quantized-field shift.
   - We also evaluate the normal-ordered thermal-photon baseline **M2** (retaining Planck occupation $n_B(\omega)$ while omitting $\frac{1}{2}\hbar\omega$), for which $\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{M2}}(T) = \Delta\Delta F_{\mathrm{th}}(T)$ and $\delta_{\mathrm{vac}}^{\mathrm{M2}} = \Delta\Delta F_{T=0}$. Under **M1** for metallic/single-mode cavities, the vacuum-attributable change exceeds the thermal correction ($|\delta_{\mathrm{vac}}^{\mathrm{M1}}| > |\Delta\Delta F_{\mathrm{th}}|$) if and only if $|\Delta\Delta F_{T=0}| > 2|\Delta\Delta F_{\mathrm{th}}(T)|$ (equivalently $\Delta\Delta F_{\mathrm{Q}}/\Delta\Delta F_{T=0} > 1/2$).

3. **Exact Extension to 3D Multimode Fabry–Pérot Cavities & The Multimode Thermal Reversal (Theorems 4–5):**
   Summing over the full 2D in-plane wavevector continuum $\mathbf{q}_\parallel$, both TE ($s$) and TM ($p$) polarizations, and all longitudinal Fabry–Pérot orders with matched free-space subtraction ($L \to \infty$ at fixed $n$) yields an intensive area-independent thermodynamic limit:
   $$\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{FP}}(L, T) = \frac{k_B T}{L}\sum_{m=0}^\infty{}' \mathcal{K}_{\mathrm{FP}}(L; i\xi_m)\,\frac{\Delta_r\alpha_{\mathrm{vib}}(i\xi_m)}{\epsilon_0}.$$
   Crucially, **extending from single-mode to realistic 3D multimode Fabry–Pérot cavities reverses the thermal-vs-vacuum dominance at room temperature:**
   - In the **single-mode resonant model**, $|\delta_{\mathrm{vac}}^{\mathrm{M1}}| > |\Delta\Delta F_{\mathrm{th}}|$ holds whenever $x_T > x_T^{*(\mathrm{1m})} = 1.63230659\dots$ (weak coupling), so every IR vibration ($\tilde\nu \ge 583\text{ cm}^{-1}$, $x_T \ge 2.80$ at $300\text{ K}$) appears ZPF-dominated.
   - In a **3D multimode Fabry–Pérot cavity**, the imaginary-frequency Casimir–Lifshitz kernel peaks at $\xi \sim c/(2L\sqrt{\varepsilon_{\mathrm{bg}}}) = \omega_c/(2\pi)$ rather than $\omega_c$. The thermal crossover is therefore controlled by cavity thickness $L$ relative to the thermal wavelength $\lambda_T(T) = \frac{\hbar c}{2\pi k_B T} \approx 1.2148\,\mu\text{m}$ at $300\text{ K}$. In the universal retarded PEC limit, the exact crossover is $\tau_L^* = L^*\sqrt{\varepsilon_{\mathrm{bg}}}/\lambda_T = 2.22771915\dots$, which at the fundamental resonant cavity length $L_{\mathrm{res}} = \pi c / (\omega_v\sqrt{\varepsilon_{\mathrm{bg}}})$ requires
     $$x_T > x_T^{*(\mathrm{FP,ret})} = \frac{2\pi^2}{\tau_L^*} = 8.86072591\dots \quad (5.43\times \text{stricter than single-mode}).$$
     Including finite vibrational dispersion $\omega_v$ and realistic Drude gold mirrors tightens this universally to $x_T^*(L_{\mathrm{res}}) \approx 10.01\text{–}10.15$ ($6.1\times$ stricter than single-mode): at $300\text{ K}$, ZPF dominance requires $L < L^*(300\text{ K}) \approx 1.38\text{–}1.83\,\mu\text{m}$ (well below resonant mid-IR cavity lengths $L_{\mathrm{res}} = 2.08\text{–}8.58\,\mu\text{m}$), or cooling below $T^*(L_{\mathrm{res}}) = 83.8\text{ K}$ ($\mathrm{S_N2}$ C–Br), $138.2\text{ K}$ ($\mathrm{S_N2}$ C–C), or $241.0\text{ K}$ (condensed C=O, $1700\text{ cm}^{-1}$). At $300\text{ K}$ and $L_{\mathrm{res}} = 8.576\,\mu\text{m}$, **$99.995\%$ of the $\mathrm{S_N2}$ zero-point shift is cancelled by the thermal correction** ($\delta\Delta_r F_{\mathrm{Q}}/\delta\Delta_r F_{T=0} = 4.60\times 10^{-5}$).
   - Both single-mode and 3D multimode equilibrium shifts are **strictly non-resonant** (monotonic in $\omega_c$ and $L$, with no peak at $L = L_{\mathrm{res}}$) and are **strictly suppressed** (never enhanced) by increasing molecular density $n$ at fixed cavity geometry due to collective dielectric screening.

4. **Exact Quantitative Regimes Exceeding Both Thermal Corrections and Reaction Uncertainty $\sigma_{\mathrm{rxn}}$ (Theorem 6):**
   For the EM vacuum-fluctuation shift $|\delta_{\mathrm{vac}}^{\mathrm{M1}}|$ to simultaneously exceed both $|\delta\Delta_r F_{\mathrm{th}}(T)|$ and chemical/experimental free-energy uncertainty $\sigma_{\mathrm{rxn}}$ (e.g., $\sigma_{\mathrm{rxn}} = 0.1\text{ kJ/mol}$ for typical $\sim 4\%$ equilibrium-constant uncertainty at $300\text{ K}$, $0.01\text{ kJ/mol}$ for high-precision $\sim 0.4\%$ calorimetry/spectroscopy, or $10^{-4}\text{ kJ/mol}$ for ultra-high-resolution cryogenic benchmarks):
   - **Standard micron-scale IR Fabry–Pérot cavities ($L \sim 2\text{–}10\,\mu\text{m}$, $T = 300\text{ K}$)** fail **both** criteria by $15\text{–}20$ orders of magnitude ($|\delta\Delta_r F_{\mathrm{Q}}^{\mathrm{FP}}| \sim 10^{-21}\text{–}10^{-15}\text{ kJ/mol}$).
   - **Joint exceedance requires extreme sub-wavelength electromagnetic confinement** (single-/few-molecule strong coupling or ultra-high mode-to-molecule density $M_{\mathrm{eff}}/N$):
     * **Localized / single-mode nanocavities ($300\text{ K}$):** $g_1 > 36\text{–}115\text{ cm}^{-1}$ ($V_{\mathrm{eff}} \lesssim 0.22\text{–}2.15\text{ nm}^3$) for selective C–Br coupling, or $g_1 > 53\text{–}169\text{ cm}^{-1}$ ($V_{\mathrm{eff}} \lesssim 0.76\text{–}7.6\text{ nm}^3$, i.e., $M_{\mathrm{eff}}/N \gtrsim 0.10\text{–}0.99$ at $\eta = 0.2$) for a strong $1700\text{ cm}^{-1}$ IR stretch at $\sigma_{\mathrm{rxn}} = 0.01\text{–}0.1\text{ kJ/mol}$.
     * **Planar 3D cavities ($300\text{ K}$, strong IR mode $1700\text{ cm}^{-1}$, $|\Delta_r\alpha_0|/\epsilon_0 = 30\,\text{\AA}^3$):** Bulk Lifshitz shifts reach $10^{-4}\text{ kJ/mol}$ only at $L \le 1.30\text{ nm}$ (Drude gold, suppressed by $\omega_v/\omega_p$ and the mirror-excess factor $1 - r_p^2$) or $L \le 2.50\text{ nm}$ (IR-plasmonic mirror, reaching $10^{-2}\text{ kJ/mol}$ at $L \le 0.54\text{ nm}$). By contrast, a molecule positioned at the **local midplane** ($z = L/2$, free of the slab-averaged $1-r_p^2$ cancellation) reaches $10^{-2}\text{ kJ/mol}$ at $L \le 1.95\text{ nm}$ and $10^{-4}\text{ kJ/mol}$ at $L \le 9.02\text{ nm}$.

All 92+ symbolic and numerical assertions in this proof are independently verified without warnings by `verify_all.py` (exact output recorded in `verification_output.txt`).

### Relation to Prior Literature (Refs. [1] and [3])

- **Already established in Ref. [1] (Sun & Ribeiro 2024):** Single-mode Pauli–Fierz ground-state reaction free-energy shifts are thermally reduced relative to $T = 0$ and vanish as $O(1/N)$ with ensemble size $N$ at fixed density.
- **Already established in Ref. [3] (Kotov *et al.*, PRL 135, 263601 (2025)):** In 3D planar Fabry–Pérot cavities, Casimir–Lifshitz ground-state shifts are non-resonant in cavity length $L$, dominated in the retarded regime by static dielectric screening, and negligible in micron-scale cavities.
- **New contributions in this work:** (i) the unified finite-temperature multi-species Matsubara reaction free-energy formula linking single-mode Pauli–Fierz and 3D Casimir–Lifshitz–Polder theories (Theorems 1 & 4); (ii) the gauge-invariant two-$\hbar$ classical-EM diagnostic (`M1` vs. `M2`, Theorem 2) proving identical vanishing of classical-field shifts ($m=0$ term for metallic/single-mode cavities) and exposing the unphysical dipole-gauge classicalization artifact; (iii) the **Multimode Thermal Reversal Theorem (Theorem 5)** with exact retarded PEC constant $\tau_L^* = 2.2277\dots$ and resonant crossover $x_T^*(L_{\mathrm{res}}) \approx 10.0\text{–}12.5$ ($5.4\times$ stricter than single-mode $1.632$); and (iv) parametric reaction-specific confinement thresholds expressed explicitly as closed-form functions of $|\Delta_r\alpha_{\mathrm{vib}}(0)|$ and $\sigma_{\mathrm{rxn}}$ with explicit weak-coupling and continuum point-dipole validity boundaries (Theorem 6).

---

## 1. Reaction Specification, Thermodynamic Definitions, and Matched Controls

### 1.1 Ground-State Chemical Reactions and Fixed-Density Thermodynamics

Consider a general ground-state chemical equilibrium among molecular species $F \in \mathcal{S}$,
$$\sum_{F \in \mathcal{S}} \tilde\nu_F F = 0,$$
where $\tilde\nu_F = +\nu_F > 0$ for products and $\tilde\nu_F = -\nu_F < 0$ for reactants. At fixed temperature $T$, cavity volume $V$, and fixed species number densities $\{n_F = N_F/V\}$ (total molecular density $n = \sum_F n_F = N/V$), the total canonical Helmholtz free energy is $F_{\mathrm{tot}}(T, V, \{N_F\}) = -k_B T \ln Z(T, V, \{N_F\})$, the chemical potential of species $F$ is $\mu_F = (\partial F_{\mathrm{tot}}/\partial N_F)_{T, V, N_{F'\neq F}}$, and the reaction Helmholtz free energy per reaction event (or per mole upon multiplying by $N_A$) is
$$\Delta_r F(T, V, \{N_F\}) = \sum_{F \in \mathcal{S}} \tilde\nu_F \mu_F(T, V, \{N_F\}).$$

Following Sun and Ribeiro [1], we evaluate the cavity-induced reaction free-energy shift against a matched control without resonant cavity coupling at the **same** temperature $T$, volume $V$, molecular Hamiltonian $\hat H_{\mathrm{mol}}$, and species densities $\{n_F\}$:
$$\Delta\Delta F_{\mathrm{rxn}}(T; \{n_F\}) \equiv \Delta_r F^{\mathrm{cav}} - \Delta_r F^{\mathrm{ctrl}} = \sum_{F \in \mathcal{S}} \tilde\nu_F \left(\mu_F^{\mathrm{cav}} - \mu_F^{\mathrm{ctrl}}\right) = \sum_{F \in \mathcal{S}} \tilde\nu_F \Delta\mu_F.$$
Under chemical equilibrium ($\Delta_r F = 0$), this shift directly governs the modification of the equilibrium reaction quotient $K = \prod_F N_F^{\tilde\nu_F}$ [1]:
$$\frac{K_{\mathrm{cav}}}{K_{\mathrm{ctrl}}} = \exp\!\left(-\beta\,\Delta\Delta F_{\mathrm{rxn}}\right), \qquad \beta \equiv \frac{1}{k_B T}.$$
A negative shift ($\Delta\Delta F_{\mathrm{rxn}} < 0$) stabilizes products relative to reactants ($K_{\mathrm{cav}} > K_{\mathrm{ctrl}}$); a positive shift stabilizes reactants ($K_{\mathrm{cav}} < K_{\mathrm{ctrl}}$).

We decompose $\Delta\Delta F_{\mathrm{rxn}}(T)$ at fixed molecular density into its exact zero-temperature (vacuum) shift and its finite-temperature thermal correction:
$$\Delta\Delta F_{\mathrm{rxn}}(T) = \Delta\Delta F_{T=0} + \Delta\Delta F_{\mathrm{th}}(T), \qquad \Delta\Delta F_{T=0} \equiv \lim_{T \to 0^+} \Delta\Delta F_{\mathrm{rxn}}(T), \qquad \Delta\Delta F_{\mathrm{th}}(T) \equiv \Delta\Delta F_{\mathrm{rxn}}(T) - \Delta\Delta F_{T=0}.$$

### 1.2 Specified Benchmark Reactions

1. **Primary Benchmark — Gas-Phase $\mathrm{S_N2}$ Reaction (Sun & Ribeiro [1]):**
   $$\mathrm{C_2H_5Br} + \mathrm{Cl^-} \rightleftharpoons \mathrm{C_2H_5Cl} + \mathrm{Br^-}.$$
   Its four bright IR-active vibrational modes (Ref. [1], Table 1) are:
   - Reactant $\mathrm{C_2H_5Br}$ ($\tilde\nu_R = -1$): C–Br stretch $\tilde\nu_{R1} = 583\text{ cm}^{-1}$ ($T_\nu = 839\text{ K}$), C–C stretch $\tilde\nu_{R2} = 964\text{ cm}^{-1}$ ($T_\nu = 1388\text{ K}$).
   - Product $\mathrm{C_2H_5Cl}$ ($\tilde\nu_P = +1$): C–Cl stretch $\tilde\nu_{P1} = 677\text{ cm}^{-1}$ ($T_\nu = 974\text{ K}$), C–C stretch $\tilde\nu_{P2} = 974\text{ cm}^{-1}$ ($T_\nu = 1402\text{ K}$).
   As in Ref. [1], the atomic ions $\mathrm{Cl^-}$ and $\mathrm{Br^-}$ have no internal vibrational transitions, and the four molecular stretches carry comparable single-molecule oscillator strengths. **Input provenance note:** The static vibrational polarizability volumes used for fixed-density calibration ($n_R = n_P = 0.5\text{ M}$) are **not** extracted from experimental/DFT gas-phase IR integrated intensities; rather, they are back-calculated as model inputs from an assumed collective coupling $\Omega_R / \omega_{R1} = 0.10$ for C–Br ($\Omega = 58.3\text{ cm}^{-1}$) via $\alpha_a(0)/\epsilon_0 = \Omega_a^2/(n_F \omega_a^2)$, yielding $33.21\,\text{\AA}^3$ (C–Br) and $24.63\,\text{\AA}^3$ (C–Cl), i.e., net $|\Delta_r\alpha(0)|/\epsilon_0 = 8.58\,\text{\AA}^3$. To decouple Theorem 6 from this specific calibration assumption, Section 6.2 expresses all regime boundaries explicitly as closed-form functions of $|\Delta_r\alpha_{\mathrm{vib}}(0)|$ and sweeps $1\text{–}100\,\text{\AA}^3$ (covering realistic gas-phase bond-stretch IR intensities of order $\sim 1\text{–}3\,\text{\AA}^3$ as well as upper-end strong-IR benchmarks).
2. **Condensed-Phase Strong-IR Benchmark:**
   A stipulated carbonyl-like strong-IR bond-reorganization benchmark ($R \rightleftharpoons P$) in a dielectric solvent ($\varepsilon_{\mathrm{bg}} = 2.0$, $n = 5\text{ M}$, $\tilde\nu_v = 1700\text{ cm}^{-1}$, $T_\nu = 2446\text{ K}$, collective $\eta = \Omega/\omega_v = 0.15$, with stipulated polarizability change $|\Delta_r\alpha_{\mathrm{vib}}(0)|/\epsilon_0 = 30.0\,\text{\AA}^3$).
3. **Anharmonic & Double-Well Benchmarks (Beyond Harmonic Approximation):**
   Quartic anharmonic ensembles $V(q) = \frac{1}{2}\omega_0^2 q^2 + \lambda_4 q^4$ ($\lambda_4 = 0.08$, $N = 1, 2, 3$) and an asymmetric double-well isomerization $V(q) = 0.22(q^2 - 2.25)^2 + 0.08 q + 0.06 q^3$ with nonlinear dipole $\mu(q) = q + 0.05 q^2$ (distinct reactant/product well frequencies $\omega_R = 2.052$, $\omega_P = 1.789$).

### 1.3 Matched Controls Without Resonant Cavity Coupling

We compare every cavity configuration against **two** explicitly matched controls at identical temperature $T$, molecular Hamiltonian $\hat H_{\mathrm{mol}}$, and molecular density $n$:
- **Control 1 (Uncoupled / Free-Space Control):** In the single-mode benchmark, the decoupled light–matter system ($g = 0$, bare molecules plus bare cavity mode $\omega_c$) [1, 5]; in the 3D multimode Fabry–Pérot cavity, the unbounded free-space medium ($L \to \infty$, equivalently mirrorless non-reflective boundaries $r_{p,s} \to 0$) containing the same molecular density $n$ [3, 6].
- **Control 2 (Off-Resonant Detuned Cavity Control):** The same cavity architecture detuned far from vibrational resonance ($\omega_c^{\mathrm{ctrl}} \neq \omega_v$ in the single-mode model; mirror spacing $L_{\mathrm{ctrl}} \neq L_{\mathrm{res}}$ in the 3D Fabry–Pérot cavity) at fixed molecular density $n$. Comparing on-resonance vs. off-resonance directly tests whether equilibrium free-energy shifts exhibit resonant enhancement at $\omega_c = \omega_v$.

---

## 2. Exact Single-Mode Pauli–Fierz / Hopfield Benchmark

### 2.1 Gauge-Invariant Hamiltonian and Exact Polariton Spectrum

Under the standard VSC timescale separation $T_{\mathrm{rot}} \ll T \ll T_\nu \ll T_{\mathrm{el}}$ [1], electronic transitions remain in their ground state, translations and rotations enter identically in cavity and control partition functions (canceling from $\Delta\Delta F_{\mathrm{rxn}}$), and the $N_F$ dipole-active vibrations of species $F$ (frequency $\omega_F$, normal coordinates $q_j$, collective bright mode $Q_B = N_F^{-1/2}\sum_{j=1}^{N_F} q_j$) couple to a single transverse cavity mode $(q_c, p_c)$ of bare frequency $\omega_c$.

In mass-weighted coordinates, the exact **dipole-gauge (Pauli–Fierz / Power–Zienau–Woolley)** Hamiltonian (including the essential dipole self-energy $\frac{1}{2}\Omega^2 Q_B^2$ guaranteeing boundedness from below and gauge invariance [4, 5]) is
$$\hat H_{\mathrm{PF}}^{\mathrm{dip}} = \hat H_{\mathrm{dark}} + \frac{\hat P_B^2}{2} + \frac{1}{2}\omega_F^2 \hat Q_B^2 + \frac{\hat p_c^2}{2} + \frac{1}{2}\omega_c^2 \left(\hat q_c + \frac{\Omega}{\omega_c}\hat Q_B\right)^2,$$
where $\Omega = 2 g \sqrt{N_F}$ is the collective coupling strength (calibrated so that at resonance $\omega_c = \omega_F$, the exact vacuum Rabi splitting is $\omega_+ - \omega_- = \Omega$, with $\Omega^2 = n_F \omega_F^2 \alpha_F(0)/\epsilon_0$ at fixed density $n_F = N_F/V$). Applying the exact unitary Göppert–Mayer transformation $\hat U_{\mathrm{GM}} = \exp\!\left(-\frac{i}{\hbar}\frac{\Omega}{\omega_c}\hat Q_B \hat p_c\right)$ yields the **Coulomb-gauge (minimal-coupling / Hopfield)** Hamiltonian (including the diamagnetic $A^2$ term $\frac{\Omega^2}{2\omega_c^2}\hat p_c^2$) [1, 3, 4]:
$$\hat H_{\mathrm{PF}}^{\mathrm{Coul}} = \hat U_{\mathrm{GM}} \hat H_{\mathrm{PF}}^{\mathrm{dip}} \hat U_{\mathrm{GM}}^\dagger = \hat H_{\mathrm{dark}} + \frac{1}{2}\left(\hat P_B + \frac{\Omega}{\omega_c}\hat p_c\right)^2 + \frac{1}{2}\omega_F^2 \hat Q_B^2 + \frac{1}{2}\hat p_c^2 + \frac{1}{2}\omega_c^2 \hat q_c^2.$$

**Theorem 1 (Exact Single-Mode Polariton Identities, Matsubara Unification, and Sign Hierarchy).**
*For arbitrary $\omega_F > 0$, $\omega_c > 0$, $\Omega > 0$, and $T > 0$:*
1. *(Gauge-invariant spectrum and exact sum/splitting identities)* Both $\hat H_{\mathrm{PF}}^{\mathrm{dip}}$ and $\hat H_{\mathrm{PF}}^{\mathrm{Coul}}$ yield $N_F - 1$ decoupled dark modes at $\omega_F$ and two hybrid polariton modes $\omega_\pm$ satisfying
   $$\omega^4 - (\omega_F^2 + \omega_c^2 + \Omega^2)\omega^2 + \omega_F^2 \omega_c^2 = 0,$$
   whence $\omega_+^2 + \omega_-^2 = \omega_F^2 + \omega_c^2 + \Omega^2$, $\omega_+ \omega_- = \omega_F \omega_c$, and **without any rotating-wave or weak-coupling approximation**:
   $$\omega_+ + \omega_- = \sqrt{(\omega_F + \omega_c)^2 + \Omega^2}, \qquad \omega_+ - \omega_- = \sqrt{(\omega_F - \omega_c)^2 + \Omega^2}.$$
2. *(Exact $T = 0$ and thermal free-energy shifts)* Relative to the uncoupled control ($g = 0$), the $N_F - 1$ dark modes cancel identically, leaving
   $$\Delta F_{\mathrm{Q}}^{\mathrm{1m}}(T) = \Delta F_{T=0}^{\mathrm{1m}} + \Delta F_{\mathrm{th}}^{\mathrm{1m}}(T),$$
   $$\Delta F_{T=0}^{\mathrm{1m}} = \frac{\hbar}{2}\left[\sqrt{(\omega_F + \omega_c)^2 + \Omega^2} - (\omega_F + \omega_c)\right] > 0, \qquad \Delta F_{\mathrm{th}}^{\mathrm{1m}}(T) = k_B T \ln\!\left[\frac{(1 - e^{-\beta\hbar\omega_+})(1 - e^{-\beta\hbar\omega_-})}{(1 - e^{-\beta\hbar\omega_F})(1 - e^{-\beta\hbar\omega_c})}\right].$$
   Differentiating with respect to $N_F$ at fixed $V$ ($\partial \Omega^2 / \partial N_F = 4 g^2 = \Omega^2 / N_F$) gives the exact per-molecule chemical-potential zero-point shift:
   $$\Delta\mu_{F, T=0}^{\mathrm{1m}} = \frac{\partial \Delta F_{T=0}^{\mathrm{1m}}}{\partial N_F} = \frac{\hbar g^2}{\sqrt{(\omega_F + \omega_c)^2 + \Omega^2}} = \frac{1}{N_F}\,\frac{\hbar\Omega^2}{4\sqrt{(\omega_F + \omega_c)^2 + \Omega^2}}.$$
3. *(Exact Matsubara factorization and multi-species generalization)* Using $\sinh(\beta\hbar\omega/2) = \frac{\beta\hbar\omega}{2}\prod_{m=1}^\infty(1 + \omega^2/\xi_m^2)$ and $\omega_+\omega_- = \omega_F\omega_c$, the $m = 0$ factor cancels identically and
   $$\Delta F_{\mathrm{Q}}^{\mathrm{1m}}(T) = k_B T \sum_{m=1}^\infty \ln\!\left(1 + \frac{\Omega^2 \xi_m^2}{(\xi_m^2 + \omega_F^2)(\xi_m^2 + \omega_c^2)}\right) = k_B T \sum_{m=1}^\infty \ln\!\left(\frac{\varepsilon(i\xi_m)\xi_m^2 + \omega_c^2}{\xi_m^2 + \omega_c^2}\right),$$
   with $\varepsilon(i\xi) = 1 + \Omega^2/(\omega_F^2 + \xi^2)$. More generally, when multiple reacting species $F$ and bright modes $a$ with $\varepsilon(i\xi) = \varepsilon_{\mathrm{bg}}(i\xi) + \sum_{F,a} n_F \alpha_{F,a}(i\xi)/\epsilon_0$ simultaneously couple to $\omega_c$, differentiating $\Delta F_{\mathrm{Q}}^{\mathrm{1m}}$ with respect to $N_F$ at fixed $V$ yields
   $$\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{1m}}(T) = \frac{k_B T}{V}\sum_{m=1}^\infty \frac{\xi_m^2}{\varepsilon(i\xi_m)\xi_m^2 + \omega_c^2}\,\frac{\Delta_r \alpha_{\mathrm{vib}}(i\xi_m)}{\epsilon_0}, \qquad \Delta_r \alpha_{\mathrm{vib}}(i\xi) \equiv \sum_{F,a} \tilde\nu_F \alpha_{F,a}(i\xi).$$
4. *(Strict sign hierarchy via Karamata's majorization inequality)* For all $\Omega > 0$ and $T > 0$,
   $$-\Delta F_{T=0}^{\mathrm{1m}} < \Delta F_{\mathrm{th}}^{\mathrm{1m}}(T) < 0 < \Delta F_{\mathrm{Q}}^{\mathrm{1m}}(T) < \Delta F_{T=0}^{\mathrm{1m}}.$$
5. *(Weak-coupling thermal reduction law and high-$T$ asymptotics)* As $\eta = \Omega/\omega_F \to 0$ with $x_0 = \beta\hbar\omega_F$ and $x_c = \beta\hbar\omega_c$,
   $$\Phi_1(x_0, x_c) \equiv \lim_{\Omega \to 0}\frac{\Delta F_{\mathrm{Q}}^{\mathrm{1m}}(T)}{\Delta F_{T=0}^{\mathrm{1m}}} = \frac{(x_0 + x_c)\left[x_0\coth(x_0/2) - x_c\coth(x_c/2)\right]}{x_0^2 - x_c^2} \xrightarrow{x_c \to x_0 = x_T} \coth\!\left(\frac{x_T}{2}\right) - \frac{x_T}{2\sinh^2(x_T/2)}.$$
   At high temperature ($\beta\hbar\omega_+ \ll 1$), the exact Wigner–Kirkwood expansion is
   $$\Delta F_{\mathrm{Q}}^{\mathrm{1m}}(T) = \frac{\hbar^2 \Omega^2}{24 k_B T} - \frac{\hbar^4 \Omega^2(\Omega^2 + 2\omega_F^2 + 2\omega_c^2)}{2880 (k_B T)^3} + O(T^{-5}).$$

**Proof.**
Part 1 follows directly from the symplectic eigenvalue polynomial $\det(i J H - \omega I) = 0$ of both $4\times 4$ quadratic forms, which gives $\omega_+^2 + \omega_-^2 = \omega_F^2 + \omega_c^2 + \Omega^2$ and $\omega_+^2 \omega_-^2 = \omega_F^2\omega_c^2$. Hence $(\omega_+ \pm \omega_-)^2 = (\omega_F \pm \omega_c)^2 + \Omega^2$. Part 2 follows from $F_{\mathrm{HO}}(\omega) = \frac{1}{2}\hbar\omega + k_B T\ln(1 - e^{-\beta\hbar\omega})$ and differentiating $\Delta F_{T=0}^{\mathrm{1m}}$ with respect to $N_F$. For Part 3, the Weierstrass product for $\sinh(\beta\hbar\omega/2)$ gives
$$\Delta F_{\mathrm{Q}}^{\mathrm{1m}}(T) = k_B T\ln\!\left(\frac{\omega_+\omega_-}{\omega_F\omega_c}\right) + k_B T\sum_{m=1}^\infty \ln\!\left[\frac{(\xi_m^2 + \omega_+^2)(\xi_m^2 + \omega_-^2)}{(\xi_m^2 + \omega_F^2)(\xi_m^2 + \omega_c^2)}\right],$$
where the $m=0$ logarithm vanishes identically because $\omega_+\omega_- = \omega_F\omega_c$, and the numerator simplifies via $(\xi_m^2+\omega_+^2)(\xi_m^2+\omega_-^2) = (\xi_m^2+\omega_F^2)(\xi_m^2+\omega_c^2) + \Omega^2\xi_m^2$. For general multi-species mixtures, the normal-mode secular determinant at imaginary frequency $i\xi_m$ is precisely $\det[\mathbf{K}_{\mathrm{tot}} + \xi_m^2 \mathbf{I}]/\det[\mathbf{K}_0 + \xi_m^2 \mathbf{I}] = [\varepsilon(i\xi_m)\xi_m^2 + \omega_c^2]/[\varepsilon_{\mathrm{bg}}(i\xi_m)\xi_m^2 + \omega_c^2]$; differentiating with respect to $N_F$ using $\partial n_F/\partial N_F = 1/V$ gives the multi-species reaction formula.

For Part 4, since $\omega_+\omega_- = \omega_F\omega_c$ and $\omega_+ + \omega_- > \omega_F + \omega_c$, we have $\ln\omega_+ + \ln\omega_- = \ln\omega_F + \ln\omega_c$ while $\ln\omega_- < \min(\ln\omega_F, \ln\omega_c) \le \max(\ln\omega_F, \ln\omega_c) < \ln\omega_+$. Thus the ordered pair $(\ln\beta\hbar\omega_+, \ln\beta\hbar\omega_-)$ strictly majorizes $(\ln\beta\hbar\omega_F, \ln\beta\hbar\omega_c)$. Defining $u(s) = \ln(1 - e^{-e^s})$ and $v(s) = \ln(2\sinh(e^s/2))$ with $y = e^s > 0$:
$$u''(s) = y\frac{e^y(1 - y) - 1}{(e^y - 1)^2} < 0, \qquad v''(s) = \frac{y(\sinh y - y)}{4\sinh^2(y/2)} > 0 \qquad \forall y > 0.$$
By Karamata's majorization inequality, strict concavity of $u$ implies $\Delta F_{\mathrm{th}}^{\mathrm{1m}}(T) = k_B T[u(\ln\beta\hbar\omega_+) + u(\ln\beta\hbar\omega_-) - u(\ln\beta\hbar\omega_F) - u(\ln\beta\hbar\omega_c)] < 0$, while strict convexity of $v$ implies $\Delta F_{\mathrm{Q}}^{\mathrm{1m}}(T) = k_B T[v(\ln\beta\hbar\omega_+) + v(\ln\beta\hbar\omega_-) - v(\ln\beta\hbar\omega_F) - v(\ln\beta\hbar\omega_c)] > 0$. Combining these yields $-\Delta F_{T=0}^{\mathrm{1m}} < \Delta F_{\mathrm{th}}^{\mathrm{1m}}(T) < 0 < \Delta F_{\mathrm{Q}}^{\mathrm{1m}}(T) < \Delta F_{T=0}^{\mathrm{1m}}$. Part 5 follows by differentiating $\Delta F_{\mathrm{Q}}^{\mathrm{1m}}$ with respect to $\Omega^2$ at $\Omega = 0$ (and taking $x_c \to x_0$ by L'Hôpital's rule), and expanding $\ln[\sinh(z/2)/(z/2)] = z^2/24 - z^4/2880 + O(z^6)$ using $\omega_+^2 + \omega_-^2 - \omega_F^2 - \omega_c^2 = \Omega^2$. (For two-level dipoles rather than harmonic oscillators, the thermal susceptibility carries an additional $\tanh(\beta\hbar\omega_F/2) \sim \beta\hbar\omega_F/2$ factor, reproducing the $O(T^{-2})$ result $\hbar^3\Omega^2\omega_F/(48 k_B^2 T^2)$ of Pilar, De Bernardis, and Rabl [5].) $\blacksquare$

*(Note on detuning control:)* At fixed molecular density $n_F$ and fixed cavity quantization volume $V$, $\Delta\mu_{F, T=0}^{\mathrm{1m}}(\omega_c) = \hbar g^2/\sqrt{(\omega_F + \omega_c)^2 + \Omega^2}$ is **strictly monotonically decreasing** in $\omega_c$—it exhibits no resonant peak at $\omega_c = \omega_F$. Even if $V = S L$ with $L = \pi c/\omega_c$ so $g^2 \propto \omega_c$, the ratio $\omega_c/\sqrt{(\omega_F + \omega_c)^2 + \Omega^2}$ remains strictly monotonic in $\omega_c$ with no peak at resonance.

### 2.2 Single-Mode Quantitative Results for the $\mathrm{S_N2}$ Reaction

Evaluating Theorem 1 on the four IR modes of $\mathrm{C_2H_5Br + Cl^- \rightleftharpoons C_2H_5Cl + Br^-}$ at $T = 300\text{ K}$ (illustrative single-mode benchmark $g = 10\text{ cm}^{-1}$, $N_F = 50$, $\Omega = 141.4\text{ cm}^{-1}$, directly matching the coupling scale of Sun & Ribeiro [1]):

| Coupled Mode | $\tilde\nu$ ($\text{cm}^{-1}$) | $x_T$ ($300\text{ K}$) | $\Delta\mu_{T=0}^{\mathrm{1m}}$ ($\text{kJ/mol}$) | $\Delta\mu_{\mathrm{th}}^{\mathrm{1m}}$ ($\text{kJ/mol}$) | $\Delta\mu_{\mathrm{Q}}^{\mathrm{1m}}$ ($\text{kJ/mol}$) | $|\Delta\mu_{\mathrm{Q}}|/|\Delta\mu_{\mathrm{th}}|$ | $F_{\mathrm{Pol}} = K_{\mathrm{cav}}/K_{\mathrm{ctrl}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| C–Br Str (R, $\mathrm{C_2H_5Br}$) | 583.0 | 2.796 | $+1.0185\times 10^{-3}$ | $-2.6015\times 10^{-4}$ | $+7.5834\times 10^{-4}$ | 2.915 | 1.000304 |
| C–Cl Str (P, $\mathrm{C_2H_5Cl}$) | 677.0 | 3.247 | $+8.7872\times 10^{-4}$ | $-1.6835\times 10^{-4}$ | $+7.1037\times 10^{-4}$ | 4.220 | 0.999715 |
| C–C Str (R, $\mathrm{C_2H_5Br}$) | 964.0 | 4.623 | $+6.1881\times 10^{-4}$ | $-4.5056\times 10^{-5}$ | $+5.7375\times 10^{-4}$ | 12.734 | 1.000230 |
| C–C Str (P, $\mathrm{C_2H_5Cl}$) | 974.0 | 4.671 | $+6.1249\times 10^{-4}$ | $-4.3030\times 10^{-5}$ | $+5.6946\times 10^{-4}$ | 13.234 | 0.999772 |

When **all four** bright modes of both $\mathrm{C_2H_5Br}$ and $\mathrm{C_2H_5Cl}$ couple simultaneously to $\omega_c = 583\text{ cm}^{-1}$ at equal $g = 10\text{ cm}^{-1}$ and $N_R = N_P = 50$, the exact multi-species formula gives:
$$\Delta\Delta F_{\mathrm{rxn}, T=0}^{\mathrm{1m}} = -7.893\times 10^{-5}\text{ kJ/mol}, \qquad \Delta\Delta F_{\mathrm{rxn, th}}^{\mathrm{1m}}(300\text{ K}) = +5.198\times 10^{-5}\text{ kJ/mol}, \qquad \Delta\Delta F_{\mathrm{rxn, Q}}^{\mathrm{1m}}(300\text{ K}) = -2.695\times 10^{-5}\text{ kJ/mol}.$$
Two features stand out: (i) because $\omega_{\mathrm{CBr}} < \omega_{\mathrm{CCl}}$, the net shift favors products ($\Delta\Delta F_{\mathrm{rxn}} < 0$), and (ii) partial reactant–product cancellation reduces the $T=0$ net shift by $\sim 13\times$ while leaving the low-frequency C–Br thermal contribution relatively larger, dropping $|\Delta\Delta F_{\mathrm{Q}}|/|\Delta\Delta F_{\mathrm{th}}|$ from $2.915$ (single-species) to $0.519$ (simultaneous 4-mode)!

---

## 3. Testing Electromagnetic Vacuum Fluctuations: Quantized Field vs. Matched Zero-Point-Omitted Treatments

To test whether a cavity-induced chemical free-energy shift is genuinely driven by **electromagnetic vacuum fluctuations**, one must compare the full quantized-field calculation against a matched treatment that (a) preserves the exact quantum molecular Hamiltonian $\hat H_{\mathrm{mol}}$ (including molecular vibrational ZPE and anharmonicity), (b) preserves the exact calibrated linear cavity response (identical bare cavity modes, mirror Fresnel reflection coefficients, collective Rabi splitting $\Omega_R$, and macroscopic polariton dispersion), and (c) omits electromagnetic zero-point fluctuations.

### 3.1 Treatment M1: Gauge-Invariant Classical Maxwell Field + Quantum Molecules ($\hbar_{\mathrm{EM}} \to 0$)

In minimal coupling (Coulomb gauge), coupling an arbitrary quantum molecular Hamiltonian $\hat H_{\mathrm{mol}} = \sum_i \hat{\mathbf{p}}_i^2/(2m_i) + V_{\mathrm{mol}}(\{\hat{\mathbf{r}}_i\})$ to a classical transverse Maxwell field $(\mathbf{A}, \mathbf{E}_\perp)$—precisely the semiclassical Maxwell–quantum-matter framework exemplified by DFTB+Maxwell [2]—yields the hybrid Hamiltonian
$$\hat H_{\mathrm{MC}}(\mathbf{A}, \mathbf{E}_\perp) = \sum_i \frac{\left[\hat{\mathbf{p}}_i - q_i \mathbf{A}(\hat{\mathbf{r}}_i)\right]^2}{2 m_i} + V_{\mathrm{mol}}(\{\hat{\mathbf{r}}_i\}) + H_{\mathrm{EM}}^{\mathrm{cl}}(\mathbf{A}, \mathbf{E}_\perp),$$
whose coupled Maxwell–Ehrenfest linear dynamics reproduce the **exact** polariton frequencies $\omega_\pm$, collective Rabi splitting $\Omega_R$, and cavity transmission spectrum [2]. Its equilibrium hybrid partition function is
$$Z_{\mathrm{M1}}(T) = \int \mathcal{D}\mathbf{A}\,\mathcal{D}\mathbf{E}_\perp\, e^{-\beta H_{\mathrm{EM}}^{\mathrm{cl}}(\mathbf{A}, \mathbf{E}_\perp)} \operatorname{Tr}_{\mathrm{mol}}\!\left[\exp\!\left(-\beta \hat H_{\mathrm{MC}}^{\mathrm{mat}}(\mathbf{A})\right)\right].$$

**Theorem 2 (Minimal-Coupling Classical-EM Invariance Theorem and Two-$\hbar$ Gauge Diagnostic).**
1. *(Exact single-mode invariance for arbitrary quantum $\hat H_{\mathrm{mol}}$)* For a spatially uniform (dipole-coupled) classical transverse field $\mathbf{A}$ coupled to **any** neutral quantum molecular system $\hat H_{\mathrm{mol}}$ (harmonic or arbitrarily anharmonic, with arbitrary intramolecular/intermolecular Coulomb potentials $V_{\mathrm{mol}}$), the operator $\hat U(\mathbf{A}) = \exp\!\left(\frac{i}{\hbar}\mathbf{A}\cdot\sum_i q_i \hat{\mathbf{r}}_i\right)$ is unitary on the molecular Hilbert space and satisfies $\hat U^\dagger(\mathbf{A}) \hat H_{\mathrm{MC}}^{\mathrm{mat}}(\mathbf{A}) \hat U(\mathbf{A}) = \hat H_{\mathrm{mol}}$. Hence $\operatorname{Tr}_{\mathrm{mol}}[e^{-\beta \hat H_{\mathrm{MC}}^{\mathrm{mat}}(\mathbf{A})}] = Z_{\mathrm{mol,Q}}^0$ identically for every field configuration $\mathbf{A}$, so
   $$Z_{\mathrm{M1}}^{\mathrm{1m}}(T) = Z_{\mathrm{EM,cl}}^0 \, Z_{\mathrm{mol,Q}}^0 \quad \Longrightarrow \quad \Delta\Delta F_{\mathrm{rxn}}^{\mathrm{M1, 1m}}(T) \equiv 0 \quad \forall T, N, \Omega_R.$$
   This generalizes the classical Bohr–van Leeuwen / Li–Nitzan–Subotnik no-shift theorem [4] to **fully quantum molecules** coupled to a classical transverse cavity field.
2. *(Exact two-$\hbar$ symplectic diagnostic and dipole-gauge classicalization pitfall)* Assign distinct Planck constants $\hbar_M$ to the molecular bright mode ($[\hat Q_B, \hat P_B] = i\hbar_M$) and $\hbar_L$ to the cavity mode ($[\hat q_c, \hat p_c] = i\hbar_L$). The symplectic energy-quantum characteristic polynomials of $\hat H_{\mathrm{PF}}^{\mathrm{Coul}}$ and $\hat H_{\mathrm{PF}}^{\mathrm{dip}}$ are respectively
   $$E^4 - \left(\hbar_M^2\omega_F^2 + \hbar_L^2\omega_c^2 + \hbar_L^2\Omega^2\right)E^2 + \hbar_M^2\hbar_L^2\omega_F^2\omega_c^2 = 0 \quad \text{(Coulomb gauge)},$$
   $$E^4 - \left(\hbar_M^2\omega_F^2 + \hbar_L^2\omega_c^2 + \hbar_M^2\Omega^2\right)E^2 + \hbar_M^2\hbar_L^2\omega_F^2\omega_c^2 = 0 \quad \text{(Dipole gauge)}.$$
   At physical QED ($\hbar_M = \hbar_L = \hbar$), the two polynomials are identical. However, taking the classical-field limit $\hbar_L \to 0$ at fixed $\hbar_M = \hbar$ gives:
   $$\lim_{\hbar_L \to 0} \Delta E_0^{\mathrm{Coul}}(\hbar, \hbar_L) = 0, \qquad \lim_{\hbar_L \to 0} \Delta E_0^{\mathrm{dip}}(\hbar, \hbar_L) = \frac{\hbar}{2}\left(\sqrt{\omega_F^2 + \Omega^2} - \omega_F\right) > \Delta E_0^{\mathrm{QED}} > 0.$$
3. *(3D multimode Fabry–Pérot projection)* In the exact Matsubara formulation of a 3D Fabry–Pérot cavity, sending $\hbar_L \to 0$ at fixed $T > 0$ and $\hbar_M = \hbar$ sends all nonzero photonic Matsubara frequencies $\xi_m^{\mathrm{EM}} = 2\pi m k_B T/\hbar_L \to \infty$ ($m \ge 1$), exponentially suppressing all $m \ge 1$ propagation factors $e^{-2\kappa_m L} \to 0$ and projecting $\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{M1, FP}}(L, T)$ onto the purely classical $m = 0$ Matsubara term $\Delta\Delta F_{\mathrm{rxn}}^{(m=0)}(L, T)$ (which vanishes identically for all metallic mirrors, as proved in Theorem 4 below).

**Proof.**
Part 1 follows immediately because $\hat U(\mathbf{A})$ shifts $\hat{\mathbf{p}}_i \mapsto \hat{\mathbf{p}}_i + q_i\mathbf{A}$ while commuting with all position operators $\hat{\mathbf{r}}_i$ and hence with $V_{\mathrm{mol}}(\{\hat{\mathbf{r}}_i\})$ and any position-space reactant/product projector $\hat P_R, \hat P_P$. Part 2 follows by diagonalizing $i J_{\hbar} H$ with $J_\hbar = \mathrm{diag}(\hbar_M i\sigma_y, \hbar_L i\sigma_y)$: in Coulomb gauge the diamagnetic term sits in the photonic momentum block (scaling with $\hbar_L^2$), whereas in dipole gauge the Göppert–Mayer transformation moves the coupling-squared term into the molecular coordinate block (scaling with $\hbar_M^2$); because $\hat U_{\mathrm{GM}}$ is canonical only when $\hbar_M = \hbar_L$, naively classicalizing $(q_c, p_c)$ in the dipole gauge violates gauge invariance and leaves an uncancelled quantum dipole self-energy. Part 3 follows directly from the exponential decay $e^{-2\sqrt{q^2 + \varepsilon(i\xi_m^{\mathrm{EM}})(\xi_m^{\mathrm{EM}})^2/c^2}\,L} \le e^{-4\pi m k_B T L/(\hbar_L c)} \to 0$ for every $m \ge 1$ as $\hbar_L \to 0^+$. $\blacksquare$

### 3.2 Comparison with Normal-Ordered Thermal-Photon Treatment (M2) and Exact Crossover Criteria

As a complementary baseline (**Treatment M2**), consider omitting only the zero-point term $\frac{1}{2}\hbar\omega$ from the Bose–Einstein spectral weight $f(\omega, T) = \frac{1}{2}\hbar\omega + \frac{\hbar\omega}{e^{\beta\hbar\omega}-1}$ in the Barash–Ginzburg / Lifshitz fluctuation-dissipation integral [3, 6] while preserving the exact calibrated polariton spectrum and bare quantum molecular free energy. This leaves strictly the thermal contribution $\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{M2}}(T) = \Delta\Delta F_{\mathrm{th}}(T)$, so the EM-ZPF-attributable change is $\delta_{\mathrm{vac}}^{\mathrm{M2}} \equiv \Delta\Delta F_{\mathrm{Q}}(T) - \Delta\Delta F_{\mathrm{M2}}(T) = \Delta\Delta F_{T=0}$.

Comparing **M1** and **M2** gives the exact criteria for the EM vacuum-fluctuation change $|\delta_{\mathrm{vac}}|$ to exceed the thermal correction $|\Delta\Delta F_{\mathrm{th}}(T)|$:
- **Under M1 (gauge-invariant classical Maxwell field):** $\delta_{\mathrm{vac}}^{\mathrm{M1}}(T) = \Delta\Delta F_{\mathrm{Q}}(T) - \Delta\Delta F^{(m=0)}(T)$. For single-mode and metallic Fabry–Pérot cavities ($\Delta\Delta F^{(m=0)} = 0$), since $\Delta\Delta F_{T=0}$ and $\Delta\Delta F_{\mathrm{th}}(T)$ have opposite signs with $|\Delta\Delta F_{\mathrm{th}}| < |\Delta\Delta F_{T=0}|$,
  $$\left|\delta_{\mathrm{vac}}^{\mathrm{M1}}(T)\right| > \left|\Delta\Delta F_{\mathrm{th}}(T)\right| \quad \Longleftrightarrow \quad \left|\Delta\Delta F_{T=0}\right| > 2\left|\Delta\Delta F_{\mathrm{th}}(T)\right| \quad \Longleftrightarrow \quad \frac{\Delta\Delta F_{\mathrm{Q}}(T)}{\Delta\Delta F_{T=0}} > \frac{1}{2}.$$
  In the resonant single-mode benchmark ($\eta \to 0$), this occurs for $\Phi_1(x_T) > 1/2$, i.e.
  $$x_T > x_T^{*(\mathrm{1m})} = 1.63230659\dots$$
  (shifting only weakly with coupling: $x_T^*(\mu) = 1.6306$ at $\eta = 0.10$, $1.6256$ at $\eta = 0.20$, $1.5915$ at $\eta = 0.50$, and $1.4855$ at $\eta = 1.00$).
- **Under M2 (normal-ordered thermal photons):** Because Karamata's inequality guarantees $|\Delta\Delta F_{\mathrm{th}}(T)| < |\Delta\Delta F_{T=0}|$ for all finite $T > 0$ in single-mode and metallic cavities, $|\delta_{\mathrm{vac}}^{\mathrm{M2}}| > |\Delta\Delta F_{\mathrm{th}}(T)|$ holds strictly at all $T > 0$, approaching equality asymptotically as $T \to \infty$ (where $|\Delta\Delta F_{\mathrm{th}}|/|\Delta\Delta F_{T=0}| \to 1^-$). Requiring a non-degenerate margin—namely that the remaining net shift $|\Delta\Delta F_{\mathrm{Q}}|$ be at least half of $|\Delta\Delta F_{T=0}|$—recovers the exact **M1** threshold identically.

---

## 4. Verification Beyond the Harmonic Approximation: Anharmonic Ensembles and Double-Well Isomerization

To confirm that Theorems 1 and 2 are not artifacts of the harmonic oscillator approximation, we perform exact numerical diagonalization (`verify_all.py`, Module 3) on three nonlinear benchmarks:

1. **Strongly Anharmonic Quartic Oscillator ($\omega_0 = \omega_c = 1$, $\lambda_4 = 0.08$, $\Omega = 0.25$):**
   Diagonalizing in a $36 \times 32$ molecular–photonic basis confirms full-QED Coulomb–Dipole gauge invariance across the lowest 10 eigenstates to $3.03\times 10^{-13}$ and free-energy gauge invariance to $\le 4.3\times 10^{-11}$ across $\beta \in \{10, 5, 3, 1.5\}$. Evaluating **M1** via 31-point Gauss–Hermite phase-space quadrature confirms $|\Delta F_{\mathrm{M1}}| \le 1.2\times 10^{-14}$ (exact zero), whereas naive dipole-gauge classicalization produces a spurious shift exceeding $\Delta F_{\mathrm{Q}}$ at every temperature (e.g., $+0.010919$ vs. $+0.007146$ at $\beta = 10$). The anharmonic shift preserves $0 < \Delta F_{\mathrm{Q}} < \Delta F_{T=0}$ and $\Delta F_{\mathrm{th}} < 0$, crossing from ZPF-dominated at $\beta = 3.0$ ($\Delta F_{\mathrm{Q}} = +0.005776$, $\Delta F_{\mathrm{th}} = -0.001373$) to thermally-dominated at $\beta = 1.5$ ($\Delta F_{\mathrm{Q}} = +0.003567 < |\Delta F_{\mathrm{th}}| = 0.003582$).
2. **Multi-Molecule Anharmonic $1/N$ Scaling ($N = 1, 2, 3$ at fixed collective $\Omega = 0.20$, $\beta = 3.0$):**
   The total cavity free-energy shift remains nearly invariant ($\Delta F_{\mathrm{tot}}(T=0) = 0.0045805, 0.0045802, 0.0045801$ for $N = 1, 2, 3$), so the per-molecule shift scales precisely as $1/N$ (ratio $\Delta F(N=1)/[\Delta F(N=3)/3] = 3.0003$).
3. **Asymmetric Double-Well Isomerization $R \rightleftharpoons P$ with Nonlinear Dipole $\mu(q) = q + 0.05 q^2$:**
   Using Colbert–Miller sinc-DVR ($55$ grid points) with well projectors $\hat P_R = \mathbf{1}_{q<0}$, $\hat P_P = \mathbf{1}_{q\ge 0}$ and $\omega_c = \omega_R = 2.052$ ($\omega_P = 1.789$, $g = 0.15$), the quantized reaction free-energy shift $\Delta\Delta F_{R\to P}^{\mathrm{Q}}$ decays monotonically with temperature from $+9.455\times 10^{-4}$ ($\beta = 8$) to $+3.873\times 10^{-4}$ ($\beta = 1$), while the matched minimal-coupling classical-EM shift **M1** vanishes identically ($|\Delta\Delta F_{R\to P}^{\mathrm{M1}}| \le 3.9\times 10^{-14}$) and naive dipole-gauge classicalization yields a $4.3\times$ spurious shift ($+4.043\times 10^{-3}$ at $\beta = 8$).

---

## 5. Rigorous Extension to Realistic 3D Multimode Fabry–Pérot Cavities

### 5.1 Exact Casimir–Lifshitz–Matsubara Reaction Free-Energy Shift

A realistic planar infrared Fabry–Pérot cavity of mirror separation $L$ and transverse area $S$ ($V = S L$) supports a 2D continuum of in-plane wavevectors $\mathbf{q}_\parallel$ ($q = |\mathbf{q}_\parallel| \in [0, \infty)$), both polarizations $\lambda \in \{p, s\}$, and all longitudinal orders. Modeling the homogeneous reactive mixture between the mirrors by its causal macroscopic Lorentz permittivity [3]
$$\varepsilon_3(i\xi; \{n_F\}) = \varepsilon_{\mathrm{bg}}(i\xi) + \sum_{F,a} \frac{n_F\,\alpha_{F,a}(i\xi)}{\epsilon_0}, \qquad \frac{\alpha_{F,a}(i\xi)}{\epsilon_0} = \frac{\alpha_{F,a}(0)}{\epsilon_0}\,\frac{\omega_{F,a}^2}{\omega_{F,a}^2 + \xi^2 + \gamma_{F,a}\xi},$$
the Barash–Ginzburg / Casimir–Lifshitz–Matsubara theorem proves that the total cavity-modified electromagnetic plus polaritonic free energy per unit area relative to the matched free-space ($L \to \infty$) control at identical density $\{n_F\}$ is [3, 6]
$$\mathcal{F}_{\mathrm{CL}}(L, T; \{n_F\}) \equiv \frac{F_{\mathrm{CL}}(L, T)}{S} = \frac{k_B T}{2\pi}\sum_{m=0}^\infty{}' \int_0^\infty q\,dq \sum_{\lambda = p, s} \ln\!\left(1 - r_\lambda^-(q, i\xi_m) r_\lambda^+(q, i\xi_m) e^{-2\kappa_3(q, i\xi_m) L}\right),$$
where the prime assigns weight $1/2$ to $m = 0$, $\kappa_3 = \sqrt{q^2 + \varepsilon_3(i\xi_m)\xi_m^2/c^2}$, $\kappa_m = \sqrt{q^2 + \varepsilon_m(i\xi_m)\xi_m^2/c^2}$, and the Fresnel reflection coefficients for identical mirrors of permittivity $\varepsilon_m(i\xi)$ are
$$r_s(q, i\xi) = \frac{\kappa_3 - \kappa_m}{\kappa_3 + \kappa_m}, \qquad r_p(q, i\xi) = \frac{\varepsilon_m(i\xi)\kappa_3 - \varepsilon_3(i\xi)\kappa_m}{\varepsilon_m(i\xi)\kappa_3 + \varepsilon_3(i\xi)\kappa_m}.$$

Because $N_F = n_F S L$, differentiating $F_{\mathrm{CL}} = S\,\mathcal{F}_{\mathrm{CL}}$ with respect to $N_F$ at fixed $S$ and $L$ gives $\partial n_F/\partial N_F = 1/(S L)$, so the cavity area $S$ cancels identically and the chemical-potential shift possesses a finite intensive thermodynamic limit ($S \to \infty$, $N \to \infty$ at fixed $n_F$ and $L$):
$$\Delta\mu_F^{\mathrm{CL}}(L, T) = \left(\frac{\partial F_{\mathrm{CL}}}{\partial N_F}\right)_{T, S, L} = \frac{1}{L}\left(\frac{\partial \mathcal{F}_{\mathrm{CL}}}{\partial n_F}\right)_{T, L}.$$

**Theorem 4 (Exact Multimode Reaction Free-Energy Shift, Metallic $m=0$ Cancellation, and Microscopic Casimir–Polder Bridge).**
1. *(Exact multimode reaction free-energy shift)* For arbitrary mirror dispersion $\varepsilon_m(i\xi)$ and arbitrary multi-species reactive permittivity $\varepsilon_3(i\xi)$,
   $$\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{FP}}(L, T) = \frac{k_B T}{L}\sum_{m=0}^\infty{}' \mathcal{K}_{\mathrm{FP}}(L; i\xi_m)\,\frac{\Delta_r \alpha_{\mathrm{vib}}(i\xi_m)}{\epsilon_0},$$
   where the strictly positive cavity response kernel is
   $$\mathcal{K}_{\mathrm{FP}}(L; i\xi) \equiv \frac{\partial}{\partial \varepsilon_3}\left[\frac{1}{2\pi}\int_0^\infty q\,dq \sum_{\lambda = p, s} \ln\!\left(1 - r_\lambda^2 e^{-2\kappa_3 L}\right)\right].$$
   For PEC mirrors ($r_p = +1$, $r_s = -1$), changing variables via $q\,dq = \kappa_3\,d\kappa_3$ integrates $\mathcal{K}_{\mathrm{PEC}}$ in exact closed form:
   $$\mathcal{K}_{\mathrm{PEC}}(L; i\xi) = \frac{\xi^2}{2\pi c^2}\left[-\ln\!\left(1 - e^{-2\sqrt{\varepsilon_3(i\xi)}\,\xi L / c}\right)\right] > 0 \quad (\xi > 0), \qquad \mathcal{K}_{\mathrm{PEC}}(L; i0) = 0.$$
2. *(Exact zero-temperature and Abel–Plana thermal decomposition)* Writing $\Phi(\xi) \equiv \frac{1}{L}\mathcal{K}_{\mathrm{FP}}(L; i\xi)\frac{\Delta_r\alpha_{\mathrm{vib}}(i\xi)}{\epsilon_0}$, the exact $T=0$ shift and thermal correction are [6]
   $$\Delta\Delta F_{T=0}^{\mathrm{FP}}(L) = \frac{\hbar}{2\pi}\int_0^\infty \Phi(\xi)\,d\xi, \qquad \Delta\Delta F_{\mathrm{th}}^{\mathrm{FP}}(L, T) = i k_B T \int_0^\infty \frac{\Phi(i t \xi_1) - \Phi(-i t \xi_1)}{e^{2\pi t} - 1}\,dt.$$
3. *(Exact $m = 0$ classical-EM cancellation for metallic mirrors and Casimir–Polder spatial equivalence)* In the non-retarded / static limit ($q \gg \xi/c$, $\kappa_3 \approx q$), integrating the trace of the scattered cavity Green tensor $\operatorname{Tr}\mathbf{G}^{\mathrm{scatt, nr}}(z, z; q, i\xi) = \frac{q r_p}{\epsilon_0(1 - r_p^2 e^{-2qL})}(e^{-2qz} + e^{-2q(L-z)})$ over $z \in (0, L)$ and subtracting the two isolated-wall half-spaces gives the exact identity
   $$\int_0^L dz\,\operatorname{Tr}\mathbf{G}^{\mathrm{scatt, nr}}(z, z; q, i\xi) - 2\int_0^\infty dz\,\operatorname{Tr}\mathbf{G}^{\mathrm{wall, nr}}(z, z; q, i\xi) = -\frac{r_p(1 - r_p^2)}{\epsilon_0}\,\frac{e^{-2qL}}{1 - r_p^2 e^{-2qL}}.$$
   In the dilute limit ($\varepsilon_3 \to 1$), because $\left.\partial r_p/\partial \varepsilon_3\right|_{\varepsilon_3=1} = -(1 - r_p^2)/2$, this equals **identically** minus the non-retarded Lifshitz derivative, proving that $\Delta\mu_F^{\mathrm{CL}}$ is the exact cavity-excess spatial average of the single-molecule Casimir–Polder free energy (free of surface-adsorption divergences). Moreover, for **any metallic mirror** ($\varepsilon_m(i0) = \infty$, both PEC and ohmic Drude metals), $r_p(q, i0) = 1$ and $r_s(q, i0) \in \{0, -1\}$, so $1 - r_p(q, i0)^2 = 0$ and
   $$\mathcal{K}_{\mathrm{metallic}}(L; i0) \equiv 0 \quad \Longrightarrow \quad \Delta\Delta F_{\mathrm{rxn}}^{\mathrm{M1, FP}}(L, T) = \Delta\Delta F_{\mathrm{rxn}}^{(m=0)}(L, T) \equiv 0.$$
   For **dielectric mirrors** with finite static permittivity $\varepsilon_m(0) < \infty$, $r_p(i0) = (\varepsilon_m(0) - \varepsilon_3(0))/(\varepsilon_m(0) + \varepsilon_3(0)) < 1$, giving a nonzero classical $m=0$ electrostatic image-screening shift $\Delta\mu_F^{(m=0)} = \frac{k_B T}{4\pi L^3}\frac{\varepsilon_m(0)}{(\varepsilon_m(0)+\varepsilon_3(0))^2}\frac{\operatorname{Li}_2(r_p^2)}{r_p}\frac{\alpha_F(0)}{\epsilon_0}$.
4. *(Non-retarded dielectric thermal law)* For dispersionless dielectric mirrors ($\varepsilon_m = \text{const}$) in the non-retarded dilute limit ($L \ll c/\omega_F$), $\mathcal{K}_{\mathrm{diel}}(L; i\xi)$ is $\xi$-independent, so the Matsubara sum evaluates in closed form:
   $$\frac{\Delta\mu_F^{\mathrm{diel, nr}}(L, T)}{\Delta\mu_F^{\mathrm{diel, nr}}(L, 0)} = \coth\!\left(\frac{x_T}{2}\right) > 1, \qquad \frac{\Delta\mu_F^{(m=0)}}{\Delta\mu_F^{\mathrm{diel, nr}}(L, 0)} = \frac{2}{x_T}, \qquad \frac{\delta_{\mathrm{vac}}^{\mathrm{M1, diel, nr}}}{\Delta\mu_F^{\mathrm{diel, nr}}(L, 0)} = \coth\!\left(\frac{x_T}{2}\right) - \frac{2}{x_T}.$$
   Hence $|\delta_{\mathrm{vac}}^{\mathrm{M1}}| > |\Delta\mu_{\mathrm{th}}|$ holds if and only if $\coth(x_T/2) - 2/x_T > \coth(x_T/2) - 1$, i.e. **$x_T > 2$ (exact)**.

**Proof.**
Part 1 follows by applying the chain rule to $\mathcal{F}_{\mathrm{CL}}$; for PEC, $\partial_{\varepsilon_3}\ln(1 - e^{-2\kappa_3 L}) = \frac{L\xi^2/(\kappa_3 c^2)}{e^{2\kappa_3 L} - 1}$, so $\kappa_3$ cancels identically against $q\,dq = \kappa_3\,d\kappa_3$, integrating immediately to $-\frac{\xi^2}{2\pi c^2}\ln(1 - e^{-2\sqrt{\varepsilon_3}\xi L/c})$. Part 2 is the standard Abel–Plana summation identity [6] (verified numerically against direct Matsubara summation to relative error $7.04\times 10^{-13}$ in `verify_all.py`). Part 3 follows by integrating $\int_0^L (e^{-2qz} + e^{-2q(L-z)})dz = (1 - e^{-2qL})/q$, subtracting $2\int_0^\infty q r_p e^{-2qz}dz = r_p$, and simplifying $\frac{1 - e^{-2qL}}{1 - r_p^2 e^{-2qL}} - 1 = -\frac{(1 - r_p^2)e^{-2qL}}{1 - r_p^2 e^{-2qL}}$; the cancellation of the $2 r_p^2 e^{-2qL}$ two-bounce terms between tangential and normal dipole components in $\operatorname{Tr}\mathbf{G}^{\mathrm{scatt, nr}}$ guarantees exact vanishing when $r_p = 1$. Part 4 follows from $k_B T \sum_{m=0}^\infty{}' \omega_F^2/(\omega_F^2 + \xi_m^2) = \frac{\hbar\omega_F}{4}\coth(\beta\hbar\omega_F/2)$ vs. $\frac{\hbar}{2\pi}\int_0^\infty \frac{\omega_F^2}{\omega_F^2+\xi^2}d\xi = \frac{\hbar\omega_F}{4}$. $\blacksquare$

### 5.2 Asymptotic $L$-Scaling, Collective Screening Suppression, and Local vs. Bulk Contrast

Three physical regimes emerge for metallic mirrors (gold Drude parameters $\hbar\omega_p = 8.9\text{ eV}$, $\hbar\gamma = 0.0357\text{ eV}$ [3]; IR-plasmonic ITO/doped-semiconductor mirror $\varepsilon_{\infty,\mathrm{IR}} = 4.0$, $\hbar\omega_{p,\mathrm{IR}} = 0.60\text{ eV}$, $\hbar\gamma_{\mathrm{IR}} = 0.01\text{ eV}$):
1. **Retarded Casimir regime ($L \gg c/\omega_v$):** At $T = 0$, $\varepsilon_3(i\xi) \approx \varepsilon_3(0)$ over the active window $\xi \lesssim c/(2L)$, recovering the static screening limit [3]:
   $$\Delta\mu_{F, T=0}^{\mathrm{CL, ret}}(L) \approx \frac{\pi^2 \hbar c}{1440\, L^4\,\varepsilon_3(0)^{3/2}}\,\frac{\alpha_F(0)}{\epsilon_0} = \frac{\pi^2 \hbar c}{1440\, n_F L^4\,\varepsilon_3(0)^{3/2}}\,\eta_F^2.$$
   Note that increasing molecular density $n_F$ (hence $\eta_F$ and $\varepsilon_3(0)$) at fixed $L$ and fixed single-molecule polarizability $\alpha_F(0)$ **strictly suppresses** $\Delta\mu_F^{\mathrm{CL}}$ via the collective screening factor $\varepsilon_3(0)^{-3/2}$ (verified in `verify_all.py`, Module 5.6: at $L = 1\,\mu\text{m}$, $\Delta\mu_0$ drops monotonically from $5.966\times 10^{-13}$ at $\eta = 0.01$ to $5.003\times 10^{-13}\text{ kJ/mol}$ at $\eta = 1.00$).
2. **Sub-wavelength non-retarded regime ($L \ll c/\omega_v$):** The vibrational polarizability cuts off at $\xi \sim \omega_v \ll c/(2L)$, breaking the $L^{-4}$ static screening approximation. For PEC mirrors, $\Delta\mu_{F,T=0}^{\mathrm{PEC}}$ transitions to $O(\hbar\omega_v^2 \alpha_F(0)/(\epsilon_0 c L^2)) \propto L^{-2}$. For real Drude mirrors, finite mirror penetration $1 - r_p(i\xi)^2 \approx 4\varepsilon_3/\varepsilon_m(i\xi)$ restores $L^{-3}$ scaling: $\Delta\mu_{F,T=0}^{\mathrm{Drude, nr}} \sim \frac{\hbar\omega_v^2}{\omega_p L^3}\frac{\alpha_F(0)}{\epsilon_0}$, suppressed relative to single-wall Casimir–Polder by the plasma-frequency mismatch $\omega_v/\omega_p$ (so IR-plasmonic mirrors with $\omega_p^* \sim \omega_v$ enhance bulk nanogap shifts by $\sim 7\text{–}10\times$ over gold!).
3. **Local midplane Casimir–Polder shift vs. bulk slab average:** For an individual reacting molecule positioned at the cavity midplane $z = L/2$ (compared against free space $L \to \infty$), there is no slab-averaged $(1 - r_p^2)$ cancellation. Its non-retarded shift is **negative** (attractive mirror-image stabilization) and satisfies the exact PEC benchmark
   $$F_{\mathrm{CP, nr}}^{\mathrm{PEC}}(z = L/2, T=0) = -\frac{7\zeta(3)}{16\pi L^3}\,\hbar\omega_v\,\frac{\alpha_F(0)}{\epsilon_0},$$
   which is $\sim 300\times$ larger in magnitude than the bulk Drude-gold Lifshitz shift at $L = 1\text{–}2\text{ nm}$ (verified in `verify_all.py`, Modules 5.4 and 6.4).

### 5.3 Full Multimode Results for the $\mathrm{S_N2}$ Reaction ($\mathrm{C_2H_5Br + Cl^- \rightleftharpoons C_2H_5Cl + Br^-}$)

Evaluating Theorem 4 with all four IR modes simultaneously ($n_R = n_P = 0.5\text{ M}$, $\Omega = 58.3\text{ cm}^{-1}$ per mode, Drude-gold mirrors, matched free-space control $L \to \infty$):

| Cavity Width $L$ ($\mu\text{m}$) | $\Delta\Delta F_{T=0}^{\mathrm{FP}}$ ($\text{kJ/mol}$) | $\Delta\Delta F_{\mathrm{th}}^{\mathrm{FP}}(300\text{ K})$ ($\text{kJ/mol}$) | $\Delta\Delta F_{\mathrm{Q}}^{\mathrm{FP}}(300\text{ K})$ ($\text{kJ/mol}$) | $\Delta\Delta F_{\mathrm{Q}}/\Delta\Delta F_{T=0}$ ($300\text{ K}$) | $\Delta\Delta F_{\mathrm{Q}}^{\mathrm{FP}}(77\text{ K})$ ($\text{kJ/mol}$) | $\Delta\Delta F_{\mathrm{Q}}/\Delta\Delta F_{T=0}$ ($77\text{ K}$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.001 | $-2.336\times 10^{-7}$ | $+7.425\times 10^{-8}$ | $-1.593\times 10^{-7}$ | $6.82\times 10^{-1}$ | $-2.309\times 10^{-7}$ | $0.9884$ |
| 0.002 | $-3.203\times 10^{-8}$ | $+1.041\times 10^{-8}$ | $-2.162\times 10^{-8}$ | $6.75\times 10^{-1}$ | $-3.167\times 10^{-8}$ | $0.9886$ |
| 0.010 | $-4.862\times 10^{-10}$ | $+1.719\times 10^{-10}$ | $-3.143\times 10^{-10}$ | $6.46\times 10^{-1}$ | $-4.813\times 10^{-10}$ | $0.9899$ |
| 0.100 | $-4.869\times 10^{-12}$ | $+2.026\times 10^{-12}$ | $-2.844\times 10^{-12}$ | $5.84\times 10^{-1}$ | $-4.830\times 10^{-12}$ | $0.9919$ |
| 0.500 | $-2.700\times 10^{-13}$ | $+1.535\times 10^{-13}$ | $-1.166\times 10^{-13}$ | $4.32\times 10^{-1}$ | $-2.664\times 10^{-13}$ | $0.9865$ |
| 1.000 | $-6.519\times 10^{-14}$ | $+4.588\times 10^{-14}$ | $-1.931\times 10^{-14}$ | $2.96\times 10^{-1}$ | $-6.364\times 10^{-14}$ | $0.9763$ |
| 2.000 | $-1.261\times 10^{-14}$ | $+1.102\times 10^{-14}$ | $-1.590\times 10^{-15}$ | $1.26\times 10^{-1}$ | $-1.194\times 10^{-14}$ | $0.9472$ |
| 5.000 | $-9.073\times 10^{-16}$ | $+9.030\times 10^{-16}$ | $-4.298\times 10^{-18}$ | $4.74\times 10^{-3}$ | $-7.150\times 10^{-16}$ | $0.7881$ |
| **8.576 ($L_{\mathrm{res}}$)** | **$-1.480\times 10^{-16}$** | **$+1.480\times 10^{-16}$** | **$-6.806\times 10^{-21}$** | **$4.60\times 10^{-5}$** | **$-7.556\times 10^{-17}$** | **$0.5105$** |
| 12.864 ($1.5 L_{\mathrm{res}}$) | $-3.403\times 10^{-17}$ | $+3.403\times 10^{-17}$ | $-3.813\times 10^{-24}$ | $1.12\times 10^{-7}$ | $-7.730\times 10^{-18}$ | $0.2272$ |

Comparing the on-resonance cavity ($L_{\mathrm{res}} = 8.576\,\mu\text{m}$) with off-resonant controls ($5.0\,\mu\text{m}$ and $12.864\,\mu\text{m}$) confirms **strict monotonicity** ($|-4.30\times 10^{-18}| > |-6.81\times 10^{-21}| > |-3.81\times 10^{-24}|$): there is **no resonant enhancement** at $L = L_{\mathrm{res}}$ [3]. Furthermore, at $300\text{ K}$ and $L_{\mathrm{res}}$, the thermal correction cancels $99.995\%$ of the $T=0$ shift!

---

## 6. Exact Quantitative Regime Classification: Exceeding Both Thermal Corrections and Reaction Uncertainty

### 6.1 Theorem 5 (Multimode Thermal Reversal Theorem)

In the retarded PEC limit, defining $\tau_L \equiv L\sqrt{\varepsilon_3(0)}/\lambda_T(T)$ with $\lambda_T(T) = \hbar c/(2\pi k_B T)$ ($1.2148\,\mu\text{m}$ at $300\text{ K}$), the exact ratio of the finite-$T$ quantum shift to the $T=0$ shift is the universal single-variable function
$$\Phi_{\mathrm{PEC, ret}}(\tau_L) \equiv \frac{\Delta\mu_{\mathrm{Q}}^{\mathrm{PEC, ret}}(L, T)}{\Delta\mu_{T=0}^{\mathrm{PEC, ret}}(L)} = \frac{360}{\pi^4}\,\tau_L^3 \sum_{m=1}^\infty m^2 \left[-\ln\!\left(1 - e^{-2 m \tau_L}\right)\right].$$
Solving $\Phi_{\mathrm{PEC, ret}}(\tau_L^*) = 1/2$ (the exact **M1** threshold $|\delta_{\mathrm{vac}}^{\mathrm{M1}}| = |\Delta\mu_{\mathrm{th}}|$) yields the universal constant
$$\tau_L^* = 2.22771915\dots$$
At the fundamental resonant Fabry–Pérot cavity length $L_{\mathrm{res}} = \pi c/(\omega_v\sqrt{\varepsilon_{\mathrm{bg}}})$, we have $\tau_L(L_{\mathrm{res}}) = 2\pi^2 / x_T$, so the exact retarded multimode crossover is
$$x_T > x_T^{*(\mathrm{FP, ret})} = \frac{2\pi^2}{\tau_L^*} = 8.86072591\dots \qquad \left(5.43\times \text{stricter than single-mode } x_T^{*(\mathrm{1m})} = 1.63230659\dots\right).$$

Including finite vibrational cutoff $\omega_v$ and realistic mirror dispersion gives the exact **M1** thermal crossover boundaries $L^*(300\text{ K})$ (requiring $L < L^*$ at $300\text{ K}$) and $T^*(L_{\mathrm{res}})$ (requiring $T < T^*$ at resonant length $L_{\mathrm{res}}$):

| Benchmark Mode | Mirror | $L_{\mathrm{res}}$ ($\mu\text{m}$) | $L^*(300\text{ K})$ ($\mu\text{m}$) | $T^*(L_{\mathrm{res}})$ (K) | $x_T^*(L_{\mathrm{res}})$ |
| :--- | :--- | :---: | :---: | :---: | :---: |
| $\mathrm{S_N2}$ C–Br ($583\text{ cm}^{-1}$, $\varepsilon_{\mathrm{bg}}=1$) | Drude Au | 8.576 | 1.384 | 83.8 | 10.01 |
| $\mathrm{S_N2}$ C–Br ($583\text{ cm}^{-1}$, $\varepsilon_{\mathrm{bg}}=1$) | PEC | 8.576 | 1.433 | 84.3 | 9.95 |
| $\mathrm{S_N2}$ C–Br ($583\text{ cm}^{-1}$, $\varepsilon_{\mathrm{bg}}=1$) | Drude IR | 8.576 | 0.906 | 78.9 | 10.63 |
| $\mathrm{S_N2}$ C–Br ($583\text{ cm}^{-1}$, $\varepsilon_{\mathrm{bg}}=1$) | Dielectric Si | 8.576 | 2.977 | 155.2 | 5.40 |
| $\mathrm{S_N2}$ C–C ($964\text{ cm}^{-1}$, $\varepsilon_{\mathrm{bg}}=1$) | Drude Au | 5.187 | 1.828 | 138.2 | 10.04 |
| $\mathrm{S_N2}$ C–C ($964\text{ cm}^{-1}$, $\varepsilon_{\mathrm{bg}}=1$) | PEC | 5.187 | 1.876 | 139.4 | 9.95 |
| $\mathrm{S_N2}$ C–C ($964\text{ cm}^{-1}$, $\varepsilon_{\mathrm{bg}}=1$) | Drude IR | 5.187 | 1.329 | 125.9 | 11.02 |
| $\mathrm{S_N2}$ C–C ($964\text{ cm}^{-1}$, $\varepsilon_{\mathrm{bg}}=1$) | Dielectric Si | 5.187 | 4.226 | 256.7 | 5.40 |
| Condensed C=O ($1700\text{ cm}^{-1}$, $\varepsilon_{\mathrm{bg}}=2$) | Drude Au | 2.080 | 1.581 | 241.0 | 10.15 |
| Condensed C=O ($1700\text{ cm}^{-1}$, $\varepsilon_{\mathrm{bg}}=2$) | PEC | 2.080 | 1.629 | 245.7 | 9.96 |
| Condensed C=O ($1700\text{ cm}^{-1}$, $\varepsilon_{\mathrm{bg}}=2$) | Drude IR | 2.080 | 1.071 | 196.4 | 12.45 |
| Condensed C=O ($1700\text{ cm}^{-1}$, $\varepsilon_{\mathrm{bg}}=2$) | Dielectric Si | 2.080 | 2.044 | 295.7 | 8.27 |

For **every** mid-IR resonant Fabry–Pérot cavity ($583\text{–}1700\text{ cm}^{-1}$) and **every** mirror material tested, $L_{\mathrm{res}} > L^*(300\text{ K})$ and $T^*(L_{\mathrm{res}}) < 300\text{ K}$: at room temperature, realistic resonant metallic Fabry–Pérot cavities universally sit on the **thermally dominated** side of the crossover ($x_T^*(L_{\mathrm{res}}) \approx 10.0\text{–}12.5$), directly reversing the single-mode benchmark ($x_T^* = 1.632$).

### 6.2 Theorem 6 (Parametric Regime Boundaries in $|\Delta_r\alpha_{\mathrm{vib}}(0)|$ and Model Validity Limits)

Within the weak-coupling single-mode Pauli–Fierz and local continuum Casimir–Lifshitz point-dipole models, a vacuum-fluctuation-induced free-energy shift exceeds both $|\Delta\Delta F_{\mathrm{th}}(T)|$ and reaction uncertainty $\sigma_{\mathrm{rxn}}$ when
$$\text{(I) } \left|\delta_{\mathrm{vac}}^{\mathrm{M1}}(T)\right| > \left|\Delta\Delta F_{\mathrm{th}}(T)\right| \qquad \text{AND} \qquad \text{(II) } \left|\delta_{\mathrm{vac}}^{\mathrm{M1}}(T)\right| > \sigma_{\mathrm{rxn}},$$
where at $300\text{ K}$, $RT = 2.494\text{ kJ/mol}$ ($\sigma_{\mathrm{rxn}} = 0.1\text{ kJ/mol} \leftrightarrow |\delta K/K| = 4.0\%$, $0.01\text{ kJ/mol} \leftrightarrow 0.40\%$, $10^{-4}\text{ kJ/mol} \leftrightarrow 4\times 10^{-5}$).

#### Parametric Scaling with $|\Delta_r\alpha_{\mathrm{vib}}(0)|$ and Regime A (Localized / Single-Mode) Thresholds ($T = 300\text{ K}$)

In the weak-to-moderate coupling regime ($g_1/\omega_v \le 0.10$), $|\delta_{\mathrm{vac}}^{\mathrm{M1,1m}}| = \hbar g_1^2 c_{\mathrm{sens}}(T) = \frac{\hbar\omega_v^2 c_{\mathrm{sens}}(T)}{4\epsilon_0 V_{\mathrm{eff}}}\,|\Delta_r\alpha_{\mathrm{vib}}(0)|$ (with $c_{\mathrm{sens}}(T) = \Phi_1(x_T)/(2\omega_v)$ for selective mode coupling, and $|\Phi_1(x_P,x_R)/(\omega_P+\omega_R) - \Phi_1(x_R)/(2\omega_R)|$ for net $\mathrm{S_N2}$). Therefore, for **arbitrary** vibrational polarizability change $\Delta\alpha_0 := |\Delta_r\alpha_{\mathrm{vib}}(0)|/\epsilon_0$, the thresholds scale explicitly as:
$$g_{1,\min}(\sigma_{\mathrm{rxn}}) = \sqrt{\frac{\sigma_{\mathrm{rxn}}}{\hbar c_{\mathrm{sens}}(T)}}, \qquad V_{\mathrm{eff},\max}(\Delta\alpha_0,\sigma_{\mathrm{rxn}}) = \frac{\hbar \omega_v^2 c_{\mathrm{sens}}(T)}{4\sigma_{\mathrm{rxn}}}\,\Delta\alpha_0, \qquad \left(\frac{M_{\mathrm{eff}}}{N}\right)_{\min} = \frac{4\sigma_{\mathrm{rxn}}}{\hbar\eta^2 \omega_v^2 c_{\mathrm{sens}}(T)},$$
and in the non-retarded 3D planar regime ($\Delta F \propto \Delta\alpha_0 / L^3$), $L_{\max}(\Delta\alpha_0,\sigma_{\mathrm{rxn}}) \propto (\Delta\alpha_0/\sigma_{\mathrm{rxn}})^{1/3}$. Evaluating these formulas on our collective-coupling-calibrated $\mathrm{S_N2}$ input ($33.21\,\text{\AA}^3$ for C–Br) and stipulated $1700\text{ cm}^{-1}$ benchmark ($30\,\text{\AA}^3$) gives:

| Reaction / Mode | $\sigma_{\mathrm{rxn}}$ ($\text{kJ/mol}$) | $g_{1,\min}$ ($\text{cm}^{-1}$) | $g_{1,\min}/\omega_v$ | $V_{\mathrm{eff},\max}$ ($\text{nm}^3$) | $(M_{\mathrm{eff}}/N)_{\min}$ ($\eta = 0.2$) | Model Validity ($g_1/\omega_v \le 0.10$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| $\mathrm{S_N2}$ C–Br only ($583\text{ cm}^{-1}$, $\Delta\alpha_0=33.21\,\text{\AA}^3$) | $0.1$ | 114.6 | 0.197 | $0.215$ | $3.86$ | **Outside weak-coupling range** (formal extrapolation) |
| $\mathrm{S_N2}$ C–Br only ($583\text{ cm}^{-1}$, $\Delta\alpha_0=33.21\,\text{\AA}^3$) | $0.01$ | 36.2 | 0.062 | $2.15$ | $0.386$ | Valid (weak/moderate) |
| $\mathrm{S_N2}$ C–Br only ($583\text{ cm}^{-1}$, $\Delta\alpha_0=33.21\,\text{\AA}^3$) | $10^{-4}$ | 3.62 | 0.0062 | $215$ | $3.86\times 10^{-3}$ | Valid (weak/moderate) |
| $\mathrm{S_N2}$ net (C–Br vs. C–Cl) | $0.1$ | 633.2 | 1.086 | $7.04\times 10^{-3}$ | $118$ | **Outside weak-coupling range** (formal extrapolation) |
| $\mathrm{S_N2}$ net (C–Br vs. C–Cl) | $0.01$ | 200.2 | 0.343 | $0.0704$ | $11.8$ | **Outside weak-coupling range** (formal extrapolation) |
| $\mathrm{S_N2}$ net (C–Br vs. C–Cl) | $10^{-4}$ | 20.0 | 0.034 | $7.04$ | $0.118$ | Valid (weak/moderate) |
| Strong IR C=O ($1700\text{ cm}^{-1}$, $\Delta\alpha_0=30\,\text{\AA}^3$) | $0.1$ | 168.9 | 0.099 | $0.759$ | $0.988$ | Valid (weak/moderate boundary) |
| Strong IR C=O ($1700\text{ cm}^{-1}$, $\Delta\alpha_0=30\,\text{\AA}^3$) | $0.01$ | 53.4 | 0.031 | $7.59$ | $0.0988$ | Valid (weak/moderate) |
| Strong IR C=O ($1700\text{ cm}^{-1}$, $\Delta\alpha_0=30\,\text{\AA}^3$) | $10^{-4}$ | 5.34 | 0.0031 | $759$ | $9.88\times 10^{-4}$ | Valid (weak/moderate) |

Rows flagged as outside the weak-coupling range ($g_1/\omega_v > 0.10$) are formal extrapolations of the perturbative quadratic formula demonstrating that the target chemical shift cannot be achieved within the weak-coupling single-mode regime (requiring non-perturbative ultrastrong cavity QED instead).

#### Regime B: 3D Planar Cavity Gap Thresholds ($T = 300\text{ K}$, $1700\text{ cm}^{-1}$, $|\Delta_r\alpha_0|/\epsilon_0 = 30\,\text{\AA}^3$)

For planar 3D cavities, condition (I) holds for $L \ll L^*(300\text{ K}) \approx 1.1\text{–}1.6\,\mu\text{m}$; condition (II) gives formal maximum mirror separations $L_{\max}$ within the continuum Drude/Lifshitz point-dipole model:

| 3D Planar Cavity Observable | $|\delta_{\mathrm{vac}}^{\mathrm{M1}}|$ at $L = 1\text{ nm}$ ($\text{kJ/mol}$) | $|\delta_{\mathrm{vac}}^{\mathrm{M1}}|$ at $L = 2\text{ nm}$ ($\text{kJ/mol}$) | $L_{\max}$ ($\sigma_{\mathrm{rxn}} = 10^{-2}$) | $L_{\max}$ ($\sigma_{\mathrm{rxn}} = 10^{-4}$) | Continuum Point-Dipole Validity ($L \ge 5\text{ nm}$) |
| :--- | :---: | :---: | :---: | :---: | :--- |
| Bulk Lifshitz (Drude Au mirrors) | $2.206\times 10^{-4}$ | $2.796\times 10^{-5}$ | $< 0.3\text{ nm}$ | $1.303\text{ nm}$ | **Outside continuum/point-dipole range** ($L < 5\text{ nm}$) |
| Bulk Lifshitz (IR-plasmonic mirrors) | $1.575\times 10^{-3}$ | $1.962\times 10^{-4}$ | $0.540\text{ nm}$ | $2.503\text{ nm}$ | **Outside continuum/point-dipole range** ($L < 5\text{ nm}$) |
| Local Midplane Casimir–Polder (Drude Au) | $7.360\times 10^{-2}$ | $9.198\times 10^{-3}$ | $1.945\text{ nm}$ | $9.021\text{ nm}$ | Valid at $10^{-4}\text{ kJ/mol}$ only (**outside** at $10^{-2}\text{ kJ/mol}$) |

Crucially, at mirror separations $L \lesssim 3\text{–}5\text{ nm}$ comparable to molecular diameters and electronic spill-out scales, local continuum Drude/Lifshitz point-dipole theory breaks down (finite molecular size, nonlocal metal dielectric response, and interfacial electronic hybridization become essential); those sub-nanometer / few-nanometer thresholds are therefore formal continuum bounds showing that bulk Casimir–Lifshitz effects **never** reach $\ge 10^{-4}\text{ kJ/mol}$ anywhere inside the continuum point-dipole validity window $L \ge 5\text{ nm}$.

#### Parametric Sensitivity Sweep Across $\Delta\alpha_0 = |\Delta_r\alpha_{\mathrm{vib}}(0)|/\epsilon_0 \in [1, 100]\,\text{\AA}^3$ ($T = 300\text{ K}$, $1700\text{ cm}^{-1}$, `verify_all.py` §6.5)

| $\Delta\alpha_0$ ($\text{\AA}^3$) | $V_{\mathrm{eff},\max}$ ($10^{-2}\text{ kJ/mol}$, $\text{nm}^3$) | $V_{\mathrm{eff},\max}$ ($10^{-4}\text{ kJ/mol}$, $\text{nm}^3$) | Au Bulk $L_{\max}$ ($10^{-4}$) | IR-Plasmonic Bulk $L_{\max}$ ($10^{-4}$) | Au Midplane CP $L_{\max}$ ($10^{-4}$) | $\mathrm{S_N2}$ C–Br $V_{\mathrm{eff},\max}$ ($10^{-4}$, $\text{nm}^3$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1.0$ | $0.2532$ | $25.32$ | $0.418\text{ nm}$ (outside) | $0.807\text{ nm}$ (outside) | $2.905\text{ nm}$ (outside) | $6.476$ |
| $3.0$ | $0.7595$ | $75.95$ | $0.603\text{ nm}$ (outside) | $1.163\text{ nm}$ (outside) | $4.190\text{ nm}$ (outside) | $19.43$ |
| $10.0$ | $2.532$ | $253.2$ | $0.902\text{ nm}$ (outside) | $1.737\text{ nm}$ (outside) | **$6.257\text{ nm}$** (valid) | $64.76$ |
| $30.0$ (benchmark) | $7.595$ | $759.5$ | $1.303\text{ nm}$ (outside) | $2.503\text{ nm}$ (outside) | **$9.021\text{ nm}$** (valid) | $194.3$ |
| $100.0$ | $25.32$ | $2532$ | $1.953\text{ nm}$ (outside) | $3.734\text{ nm}$ (outside) | **$13.466\text{ nm}$** (valid) | $647.6$ |

Across the entire justified range $1\text{–}100\,\text{\AA}^3$ (covering realistic gas-phase bond stretches $\sim 1\text{–}3\,\text{\AA}^3$ through strong carbonyl modes), bulk Drude-Au and IR-plasmonic Lifshitz shifts never reach $10^{-4}\text{ kJ/mol}$ inside the continuum validity domain $L \ge 5\text{ nm}$.

### 6.3 Model-Based Verdict on Equilibrium VSC Thermodynamics

Combining Theorems 1–6 yields a model-based partial answer to **PC-004757** within equilibrium Pauli–Fierz / Hopfield and continuum Casimir–Lifshitz point-dipole thermodynamics:
1. **Standard collective VSC in unpumped micron-scale infrared Fabry–Pérot cavities ($L \sim 2\text{–}10\,\mu\text{m}$, $T \approx 300\text{ K}$)** lies deeply in the **thermally cancelled, sub-uncertainty regime**: bulk equilibrium vacuum shifts are $\sim 10^{-21}\text{–}10^{-15}\text{ kJ/mol}$, $>99\%$ cancelled by thermal corrections, non-resonant in cavity length $L$, and strictly suppressed by collective dielectric screening. Any large resonant chemical equilibrium or rate modification observed in micron-scale cavities at room temperature cannot arise from equilibrium ground-state electromagnetic vacuum-fluctuation free-energy shifts within standard Pauli–Fierz / Casimir–Lifshitz thermodynamics, pointing instead to non-equilibrium dynamics, collective intermolecular correlation instabilities [7, 8], or mirror/surface/artifactual mechanisms.
2. **The exact regime where electromagnetic vacuum fluctuations exceed BOTH thermal corrections and reaction uncertainty** requires simultaneously:
   - **Thermal criterion:** $L < L^*(T) \approx (1.1\text{–}1.6)\,\lambda_T(T)$ in planar 3D cavities (or $T < T^*(L_{\mathrm{res}}) \approx \hbar\omega_v / (10 k_B)$ at resonant mirror spacing, vs. $T < \hbar\omega_v / (1.632 k_B)$ in localized single-mode cavities), **and**
   - **Confinement / mode-density criterion:** extreme sub-wavelength electromagnetic confinement—either localized plasmonic/picocavity mode volumes $V_{\mathrm{eff}} \lesssim 0.2\text{–}8\text{ nm}^3$ ($g_1/\omega_v \gtrsim 0.03\text{–}0.20$, $M_{\mathrm{eff}}/N \gtrsim 0.1$) or planar nanogaps $L \lesssim 1\text{–}9\text{ nm}$ (especially with IR-resonant plasmonic/polaritonic mirrors or molecules localized near cavity midplanes/surfaces)—or ultra-high-precision cryogenic measurements ($\sigma_{\mathrm{rxn}} \lesssim 10^{-4}\text{ kJ/mol}$).

---

## References (Directly Fetched and Verified)

1. K. Sun and R. F. Ribeiro, *"Theoretical formulation of chemical equilibrium under vibrational strong coupling,"* **Nature Communications** 15, 2405 (2024), doi:10.1038/s41467-024-46442-1.
2. D. Sidler, C. M. Bustamante, F. P. Bonafé, M. Ruggenthaler, M. Sukharev, and A. Rubio, *"Density-Functional Tight Binding Meets Maxwell: Unraveling the Mysteries of (Strong) Light-Matter Coupling Efficiently,"* arXiv:2509.10111 (2025).
3. O. V. Kotov, J. Feist, F. J. García-Vidal, and T. O. Shegai, *"Casimir-Lifshitz Theory for Cavity Modification of Ground-State Energy,"* **Physical Review Letters** 135, 263601 (2025), doi:10.1103/v79d-tty5, arXiv:2509.05156.
4. T. E. Li, A. Nitzan, and J. E. Subotnik, *"On the Origin of Ground-State Vacuum-Field Catalysis: Equilibrium Consideration,"* **Journal of Chemical Physics** 152, 234107 (2020), doi:10.1063/5.0006472, arXiv:2002.09977.
5. P. Pilar, D. De Bernardis, and P. Rabl, *"Thermodynamics of ultrastrongly coupled light-matter systems,"* **Quantum** 4, 335 (2020), doi:10.22331/q-2020-09-28-335, arXiv:2003.11556.
6. G. L. Klimchitskaya, U. Mohideen, and V. M. Mostepanenko, *"The Casimir force between real materials: experiment and theory,"* **Reviews of Modern Physics** 81, 1827–1885 (2009), doi:10.1103/RevModPhys.81.1827, arXiv:0902.4022.
7. Y. Ashida, A. İmamoğlu, J. Faist, D. Jaksch, A. Cavalleri, and E. Demler, *"Quantum Electrodynamic Control of Matter: Cavity-Enhanced Ferroelectric Phase Transition,"* **Physical Review X** 10, 041027 (2020), doi:10.1103/PhysRevX.10.041027, arXiv:2003.13695.
8. D. Sidler, M. Ruggenthaler, and A. Rubio, *"Collectively-modified inter-molecular electron correlations: The connection of polaritonic chemistry and spin glass physics,"* arXiv:2409.08986 (2024).
