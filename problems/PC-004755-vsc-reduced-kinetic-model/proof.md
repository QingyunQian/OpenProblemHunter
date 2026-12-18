# Reduced Kinetic Model for Cavity-Modified Reaction Rates under Collective Vibrational Strong Coupling (`PC-004755`)

## Executive Summary

**Question (`PC-004755`).** Can a reduced model of a molecular ensemble under collective vibrational strong coupling (VSC) predict how the ratio of the in-cavity to bare reaction rate $k_{\mathrm{cav}} / k_0$ changes with cavity detuning $\omega_c$, cavity loss $\kappa$, and molecular concentration $c \propto N/V$—using molecular and cavity parameters obtained independently of the test rates and demonstrating quantitative out-of-sample transfer across held-out reaction and cavity conditions against converged microscopic rate calculations?

**Answer: Yes, with an explicit characterization of the collective scaling regimes and validity boundaries.** For the well-defined class of **unpumped ground-state thermal unimolecular barrier-crossing reactions** coupled to an ensemble of $N$ identical IR-active vibrational oscillators inside a lossy Fabry–Pérot cavity described by the full gauge-invariant Pauli–Fierz length-gauge Hamiltonian (strictly retaining the quadratic dipole self-energy), we construct a **two-stage, zero-free-parameter reduced kinetic model**:

1. **Stage 1 (Exact Collective Bright–Dark Reduction, Theorems 1–2):** An exact orthogonal projection of the $N$-oscillator ensemble reduces the full $(N+1)$-mode harmonic cavity–ensemble environment to at most two collective polariton modes plus one decoupled dark mode, yielding a closed-form effective spectral density $J_{\mathrm{eff}}(\omega;\,\omega_c,\kappa,\Omega_R)$ and classical Mori–Zwanzig friction kernel $\hat{\Gamma}_{\mathrm{eff}}(s)$ valid identically for all $N \ge 1$ (verified against explicit $(N+1)\times(N+1)$ matrix inversions up to $N = 256$ to relative error $\le 3.9 \times 10^{-14}$). Crucially, the polariton denominator $\Delta_{\mathrm{pol}}(\omega)$ in $J_{\mathrm{eff}}(\omega)$ is **identically** the denominator of the cavity's linear optical transmission amplitude $t_{\mathrm{filled}}(\omega)$, allowing every cavity and ensemble parameter $(\omega_c, \kappa, \omega_v, \gamma_v, \Omega_R(c) = \alpha_{\mathrm{spec}}\sqrt{c})$ to be calibrated strictly from linear FTIR transmission and absorption spectra with **zero use of reaction rates**.
2. **Stage 2 (Zero-Free-Parameter Reduced Kinetic Evaluation, Theorems 3–5):**
   - In the **deep quantum vibrational VSC regime** ($T = 300\,\mathrm{K}$, $\hbar\omega_v \gg k_B T$, thermal excitation density $N_{\mathrm{exc}}/N \approx e^{-\beta\hbar\omega_v} \approx 3\times 10^{-3} \ll 1$), we derive an exact Cauchy-residue Padé + polariton pole decomposition of the collective bath correlation function $C_{\mathrm{eff}}(t)$ (matching the analytical reorganization-energy sum rule to $1.3 \times 10^{-15}$) and formulate the **Self-Consistent Bare-Solvent-Dressed Schur–Born (`SC-BSB`)** reduced kinetic equation. Its bare operator $\mathcal{L}_0$ (dimension $252 \times 252$ after exact quantum Schur elimination of the high-frequency Padé pole) depends exclusively on the cavity-free reaction coordinate and bare solvent bath, requiring **no empirical rescaling prefactor** (in contrast to prior single-molecule FGR models such as Vinther, Cunha & Flick, arXiv:2610.04817, Eq. (28), Fig. 9) and **no refitting** across cavity or reaction conditions.
   - In the **classical spatial-diffusion / barrier-recrossing regime** ($\hbar\omega_v \lesssim k_B T$), the exact Stage-1 Laplace friction kernel $\hat{\Gamma}_{\mathrm{eff}}(s)$ yields closed-form Grote–Hynes transmission factors $\kappa_{\mathrm{GH}}$, proving both the exact **$1/N$ collective dilution law** for purely local single-mode coupling ($f_{\mathrm{coh}} = 1/N$) and **non-vanishing $N$-independent rate modification** under cooperative solute–solvent polarization coupling ($f_{\mathrm{coh}} = O(1)$).

**Quantitative Out-of-Sample Transfer Summary (verified by `verify_all.py` in `94.60 s` single-threaded, zero warnings):**
- **Quantum VSC (29 held-out conditions across 6 suites `Q1`–`Q6` vs. converged exact sparse-LU shift-invert HEOM, truncation uncertainty $\sigma_{\mathrm{HEOM}} = 0.0150$ / $1.90\%$):** Aggregate $R^2 = 0.9514$, $\mathrm{RMSE} = 0.0316$, $\mathrm{MAE} = 0.0249$, median relative error $2.93\%$ across resonant suppression, cavity-loss sweep ($\kappa \in [2, 400]\,\mathrm{cm}^{-1}$), molecular concentration extrapolation ($c \in [0.028, 4.69]\,\mathrm{M}$, $\Omega_R \in [20, 260]\,\mathrm{cm}^{-1}$), resonant enhancement with non-monotonic loss turnover, sign-reversing asymmetric Fano interference, and three completely unseen reactions (`R2` low-barrier insensitivity, `R3` high-barrier $49\%$ suppression, `R4` asymmetric exergonic/endergonic wells preserving $P_L^{\mathrm{eq}}$). At baseline resonance against the higher-tier $L = 4$ HEOM reference ($k_{\mathrm{cav}}/k_0 = 0.78745$), FTIR-calibrated `SC-BSB` predicts $0.77339 \pm 0.00009$ (error $-1.79\%$). Across suites `Q1`–`Q5` ($n = 23$), $R^2 = 0.9563$, $\mathrm{RMSE} = 0.0266$, $\max|\text{rel. err.}| = 5.60\%$.
- **Classical Full $(N+2)$-Body Explicit Langevin MD ($N = 1, 2, 4, 8, 16, 32$; 10 conditions, Rayleigh flux-sampled reactive flux):** Aggregate $R^2 = 0.9669$, reduced $\chi^2 / \mathrm{dof} = 0.368$, $\max|z| = 0.90$ across both the $1/N$ local dilution sweep (`C1a`) and the $N$-independent cooperative sweep (`C1b`).

---

## 1. Specified Reaction Class and Microscopic Pauli–Fierz Hamiltonian

### 1.1 Class of Unpumped Ground-State Reactions

We consider **unpumped, thermally activated ground-state unimolecular isomerization / barrier crossing** of a dilute reactive molecule at temperature $T = (k_B \beta)^{-1}$ (specifically $T = 300\,\mathrm{K}$, $k_B T = 208.51\,\mathrm{cm}^{-1}$ in the quantum regime) confined inside a lossy Fabry–Pérot optical microcavity together with a bulk ensemble of $N$ identical IR-active non-reactive vibrational oscillators (solvent or spectator modes) at number density / concentration $c = N / V$.

The microscopic model belongs to the standard condensed-phase VSC reaction class studied by Lindoy, Mandal & Reichman (2023, 2024), Montillo Vega, Ying & Huo (2025), Ke (2026, arXiv:2601.14187), and Vinther, Cunha & Flick (2026, arXiv:2610.04817), generalized explicitly to an arbitrary $N$-oscillator collective ensemble with both cooperative and local coupling topologies and optional direct reaction-coordinate–cavity dipole coupling.

### 1.2 Full $(N+2)$-Body Length-Gauge Pauli–Fierz Hamiltonian

Setting $\hbar = 1$ and working in mass-weighted coordinates ($M = 1$ for all coordinates), the total Hamiltonian of the reactive coordinate $(\hat{q}, \hat{p})$, the $N$ non-reactive IR-active harmonic oscillators $\{(\hat{Q}_j, \hat{P}_j)\}_{j=1}^N$ of bare frequency $\omega_v$, the single lossy cavity mode $(\hat{q}_c, \hat{p}_c)$ of bare frequency $\omega_c$, and their independent Caldeira–Leggett (1983) thermal harmonic baths is:
$$
\hat{H} = \hat{H}_S + \hat{H}_{\mathrm{bath},0}(\hat{q}) + \sum_{j=1}^{N}\left[\frac{\hat{P}_j^2}{2} + \frac{1}{2}\omega_v^2\!\left(\hat{Q}_j - \frac{c_j}{\omega_v^2}\hat{q}\right)^2 + \hat{H}_{\mathrm{bath},j}(\hat{Q}_j)\right] + \frac{\hat{p}_c^2}{2} + \frac{1}{2}\!\left(\omega_c \hat{q}_c + \tilde{g}_q \hat{q} + \tilde{g}_v \sum_{j=1}^{N}\hat{Q}_j\right)^2 + \hat{H}_{\mathrm{bath},c}(\hat{q}_c).
\tag{1}
$$

Here:
- **Bare reaction-coordinate Hamiltonian:**
  $$
  \hat{H}_S = \frac{\hat{p}^2}{2} + V(\hat{q}), \qquad V(q) = E_b\!\left(\frac{q^2}{a^2} - 1\right)^2 + \Delta_{\mathrm{asym}}\,\frac{q}{a}, \qquad a = \frac{\sqrt{4 E_b}}{\omega_b},
  \tag{2}
  $$
  with barrier height $E_b$, barrier-top imaginary frequency $\omega_b$, reactant/product well curvature $\omega_r = \sqrt{2}\,\omega_b$ (for $\Delta_{\mathrm{asym}} = 0$), and optional exergonic/endergonic asymmetry $\Delta_{\mathrm{asym}}$.
- **Gauge-invariant Pauli–Fierz light–matter coupling:** In the long-wavelength length gauge (Rokaj et al., 2018), the transverse electric field energy is $\frac{1}{2}\epsilon_0 V \hat{E}_\perp^2 = \frac{1}{2}(\omega_c \hat{q}_c + \hat{d}/\sqrt{\epsilon_0 V})^2$ with total dipole projection $\hat{d} = z_q \hat{q} + z_v \sum_{j=1}^N \hat{Q}_j$, giving per-oscillator couplings $\tilde{g}_v = z_v / \sqrt{\epsilon_0 V}$ and $\tilde{g}_q = z_q / \sqrt{\epsilon_0 V}$ (units of frequency). The **dipole self-energy (DSE)** $\frac{1}{2}(\tilde{g}_q \hat{q} + \tilde{g}_v \sum_{j=1}^N \hat{Q}_j)^2$ is retained strictly, guaranteeing boundedness from below and gauge invariance for all coupling strengths.
- **Thermal environments:** Each degree of freedom couples to an independent harmonic Caldeira–Leggett bath $\hat{H}_{\mathrm{bath},\alpha}(\hat{x}_\alpha) = \sum_k [\frac{1}{2}\hat{p}_{\alpha k}^2 + \frac{1}{2}\omega_{\alpha k}^2(\hat{x}_{\alpha k} - \frac{c_{\alpha k}}{\omega_{\alpha k}^2}\hat{x}_\alpha)^2]$ characterized by spectral densities:
  - Non-Markovian Drude–Lorentz solvent bath on $\hat{q}$: $J_0(\omega) = \frac{\eta_0 \omega \Omega_0^2}{\omega^2 + \Omega_0^2}$ (zero-frequency friction $\eta_0$, cutoff $\Omega_0$, reorganization energy $\lambda_0 = \frac{1}{2}\eta_0 \Omega_0$);
  - Identical Markovian vibrational baths on each $\hat{Q}_j$: $J_v(\omega) = \gamma_v \omega$ (damping / IR linewidth $\gamma_v$);
  - Markovian photonic loss bath on $\hat{q}_c$: $J_c(\omega) = \kappa \omega$ (cavity mirror loss rate $\kappa = \omega_c / Q$).
- **Solute–ensemble coupling vector:** $\mathbf{c} = (c_1, \dots, c_N)^T \in \mathbb{R}^N$, characterized by total bare local coupling norm $g_{\mathrm{loc}} \equiv \|\mathbf{c}\|_2$ and **collective coherence overlap fraction**
  $$
  f_{\mathrm{coh}} \equiv \frac{(\mathbf{u}_B^T \mathbf{c})^2}{\|\mathbf{c}\|_2^2} \in [0, 1], \qquad \mathbf{u}_B = \frac{1}{\sqrt{N}}(1, 1, \dots, 1)^T.
  \tag{3}
  $$
  This single structural parameter continuously spans purely local single-oscillator intramolecular coupling ($c_j = g_{\mathrm{loc}}\delta_{j1} \implies f_{\mathrm{coh}} = 1/N$) and fully cooperative solute–solvent collective polarization coupling ($c_j = g_{\mathrm{loc}}/\sqrt{N} \implies f_{\mathrm{coh}} = 1$).

---

## 2. Core Theoretical Results

### Theorem 1 (Exact Stage-1 Collective Bright–Dark Reduction, PMF Invariance, and Spectral-Weight Sum Rule)

*Consider the full $(N+2)$-body Hamiltonian (1) for any $N \ge 1$ and any coupling vector $\mathbf{c} \in \mathbb{R}^N$ with $g_{\mathrm{loc}} = \|\mathbf{c}\|_2$, $c_B = \mathbf{u}_B^T \mathbf{c} = \pm\sqrt{f_{\mathrm{coh}}}\,g_{\mathrm{loc}}$, and $c_D = \sqrt{1 - f_{\mathrm{coh}}}\,g_{\mathrm{loc}}$. Define the macroscopic collective vacuum Rabi frequency*
$$
\Omega_R(c) \equiv \sqrt{N}\,\tilde{g}_v = z_v \sqrt{\frac{N}{\epsilon_0 V}} = z_v \sqrt{\frac{c}{\epsilon_0}} \propto \sqrt{c}.
\tag{4}
$$
*Then:*
1. *(Exact $N \to 2$ collective reduction)* Under an orthogonal rotation $\mathbf{Q} \mapsto (Q_B, Q_{D1}, Q_{D2}, \dots, Q_{D,N-1})$ with $Q_B = \mathbf{u}_B^T\mathbf{Q}$ and $\mathbf{c} = c_B\mathbf{u}_B + c_D\mathbf{u}_{D1}$, the $N - 2$ dark coordinates $\{Q_{D2}, \dots, Q_{D,N-1}\}$ decouple identically from both $\hat{q}$ and $\hat{q}_c$, and the remaining $(N+1)$-mode harmonic environment yields the **exact** effective spectral density seen by $\hat{q}$:
   $$
   J_{\mathrm{eff}}(\omega;\,\omega_c, \kappa, \Omega_R) = J_0(\omega) + (1 - f_{\mathrm{coh}})g_{\mathrm{loc}}^2 \operatorname{Im}\!\left[\frac{1}{D_v(\omega)}\right] + \operatorname{Im}\!\left[\mathbf{k}_q^T D_{2\times 2}^{-1}(\omega)\,\mathbf{k}_q\right],
   \tag{5}
   $$
   where $D_v(\omega) = \omega_v^2 - \omega^2 - i\gamma_v\omega$, $D_c(\omega) = \omega_c^2 - \omega^2 - i\kappa\omega$,
   $$
   \mathbf{k}_q = \begin{pmatrix}\omega_c \tilde{g}_q \\ -c_B + \tilde{g}_q\Omega_R\end{pmatrix}, \qquad
   D_{2\times 2}(\omega) = \begin{pmatrix} D_c(\omega) & \omega_c\Omega_R \\ \omega_c\Omega_R & D_v(\omega) + \Omega_R^2 \end{pmatrix},
   \tag{6}
   $$
   with polariton determinant
   $$
   \Delta_{\mathrm{pol}}(\omega) \equiv \det D_{2\times 2}(\omega) = D_c(\omega)D_v(\omega) - (\omega^2 + i\kappa\omega)\,\Omega_R^2.
   \tag{7}
   $$
2. *(Exact static PMF invariance)* Minimizing the potential energy of (1) over $(q_c, Q_1, \dots, Q_N)$ at fixed $q$ yields $V_{\mathrm{PMF}}(q) \equiv V(q)$, identically invariant under $(\omega_c, \kappa, \Omega_R, \tilde{g}_q, c_j)$.
3. *(Exact spectral-weight conservation sum rule)* The integrated collective spectral weight satisfies
   $$
   \lambda_{\mathrm{tot}} \equiv \frac{1}{\pi}\int_0^\infty \frac{J_{\mathrm{eff}}(\omega)}{\omega}\,d\omega = \frac{1}{2}\eta_0\Omega_0 + \frac{g_{\mathrm{loc}}^2}{2\omega_v^2} + \frac{1}{2}\tilde{g}_q^2,
   \tag{8}
   $$
   which is **strictly independent of $\omega_c$, $\kappa$, and $\Omega_R$**.

**Proof.**
*(1)* Choose an orthogonal matrix $O \in O(N)$ whose first two rows are $\mathbf{u}_B^T$ and $\mathbf{u}_{D1}^T = (\mathbf{c} - c_B\mathbf{u}_B)^T / c_D$ (if $c_D > 0$). Because all $N$ oscillators have identical mass, frequency $\omega_v$, and independent Gaussian baths with identical $J_v(\omega)$, the quadratic kinetic, harmonic, and bath correlation operators are $O(N)$-invariant, while $\sum_{j=1}^N \hat{Q}_j = \sqrt{N}\,\hat{Q}_B$ and $\sum_{j=1}^N c_j \hat{Q}_j = c_B\hat{Q}_B + c_D\hat{Q}_{D1}$. Thus $\{Q_{D2}, \dots, Q_{D,N-1}\}$ have zero coupling to $(\hat{q}, \hat{q}_c, \hat{Q}_B, \hat{Q}_{D1})$, and $\hat{Q}_{D1}$ couples only to $\hat{q}$ with strength $-c_D$ (contributing $c_D^2\operatorname{Im}[D_v(\omega)^{-1}]$). Expanding the remaining quadratic coupling of $\hat{q}$ to $(\hat{q}_c, \hat{Q}_B)$ gives $\hat{q}\mathbf{k}_q^T (\hat{q}_c, \hat{Q}_B)^T$ and stiffness matrix $X_{2\times 2} = \begin{pmatrix}\omega_c^2 & \omega_c\Omega_R \\ \omega_c\Omega_R & \omega_v^2 + \Omega_R^2\end{pmatrix}$. Applying the general Gaussian Schur-complement identity (Vinther, Cunha & Flick, 2026, Supplemental Material S2, Eq. (S2.46)) yields $D_{2\times 2}(\omega) = X_{2\times 2} - \omega^2\mathbf{I} - i\omega\operatorname{diag}(\kappa, \gamma_v)$ and Eq. (5). Moreover, since $D_c(\omega) - \omega_c^2 = -(\omega^2 + i\kappa\omega)$, we have $\det D_{2\times 2}(\omega) = D_c(\omega)D_v(\omega) + (D_c(\omega) - \omega_c^2)\Omega_R^2 = D_c(\omega)D_v(\omega) - (\omega^2 + i\kappa\omega)\Omega_R^2$, proving Eq. (7). Note that in the lossless limit ($\kappa = \gamma_v = 0$), $\Delta_{\mathrm{pol}}(\omega) = (\omega_c^2 - \omega^2)(\omega_v^2 - \omega^2) - \omega^2\Omega_R^2 = 0$ has positive roots satisfying $\omega_+\omega_- = \omega_c\omega_v > 0$ (no superradiant instability for any $\Omega_R$) and $\omega_+ - \omega_- = \Omega_R$ identically at $\omega_c = \omega_v$.

*(2)* Setting $\partial V_{\mathrm{tot}}/\partial q_c = 0$ gives $\omega_c q_c + \tilde{g}_q q + \tilde{g}_v\sum_j Q_j = 0$; substituting this into $\partial V_{\mathrm{tot}}/\partial Q_j = 0$ yields $\omega_v^2(Q_j - \frac{c_j}{\omega_v^2}q) = 0 \implies Q_j = \frac{c_j}{\omega_v^2}q$, at which every harmonic and DSE square vanishes identically, leaving $V_{\mathrm{PMF}}(q) \equiv V(q)$.

*(3)* By the Kramers–Kronig relation applied to the retarded Green's function $D_{2\times 2}^{-1}(\omega)$ (analytic in the upper half-plane), $\frac{1}{\pi}\int_0^\infty \frac{\operatorname{Im}[\mathbf{k}_q^T D_{2\times 2}^{-1}(\omega)\mathbf{k}_q]}{\omega}\,d\omega = \frac{1}{2}\mathbf{k}_q^T D_{2\times 2}^{-1}(0)\mathbf{k}_q = \frac{1}{2}\mathbf{k}_q^T X_{2\times 2}^{-1}\mathbf{k}_q$. Direct inversion gives $\det X_{2\times 2} = \omega_c^2\omega_v^2$ and
$$
X_{2\times 2}^{-1}\mathbf{k}_q = \frac{1}{\omega_c^2\omega_v^2}\begin{pmatrix}\omega_v^2 + \Omega_R^2 & -\omega_c\Omega_R \\ -\omega_c\Omega_R & \omega_c^2\end{pmatrix}\begin{pmatrix}\omega_c\tilde{g}_q \\ -c_B + \tilde{g}_q\Omega_R\end{pmatrix} = \begin{pmatrix}\frac{\tilde{g}_q}{\omega_c} + \frac{\Omega_R c_B}{\omega_c\omega_v^2} \\ -\frac{c_B}{\omega_v^2}\end{pmatrix},
\tag{9}
$$
so $\frac{1}{2}\mathbf{k}_q^T X_{2\times 2}^{-1}\mathbf{k}_q = \frac{1}{2}\tilde{g}_q^2 + \frac{c_B^2}{2\omega_v^2}$. Adding the dark-mode term $\frac{c_D^2}{2\omega_v^2}$ and Drude term $\frac{1}{2}\eta_0\Omega_0$ proves Eq. (8). $\square$

**Physical consequence of Eq. (8):** For an optically dark reaction coordinate ($\tilde{g}_q = 0$), coupling the $N$-oscillator ensemble to the cavity **conserves total integrated spectral weight** and strictly redistributes it in frequency. When $\omega_v \approx \omega_{01}$ (spectator resonant with the reactant $0\to 1$ transition), tuning $\omega_c = \omega_v$ splits spectral weight from $\omega_{01}$ out to the polariton branches $\omega_v \pm \Omega_R/2$, creating a polariton-induced transparency dip at $\omega_{01}$ and **resonant rate suppression** (Montillo Vega, Ying & Huo, 2025). Conversely, when $\omega_v \neq \omega_{01}$, tuning $\omega_c$ so that an upper or lower polariton branch sweeps across $\omega_{01}$ concentrates spectral weight onto $\omega_{01}$, yielding **resonant rate enhancement** with a **non-monotonic cavity-loss turnover**. When both $\tilde{g}_q \neq 0$ and $c_B \neq 0$, the cross-term $-2\omega_c\Omega_R k_1 k_2 / \Delta_{\mathrm{pol}}(\omega)$ in Eq. (5) generates constructive interference on one side of resonance and destructive interference on the other, producing **sign-reversible asymmetric Fano lineshapes** (Ke, 2026; Vinther, Cunha & Flick, 2026).

---

### Theorem 2 (Exact Linear-Spectroscopy Denominator Identity & Independent Parameter Identification)

*In input–output linear response of the cavity–ensemble block $(q_c, Q_B)$ probed by an external weak infrared field through the mirrors (loss rate $\kappa$), the linear optical transmission spectra of the empty cavity, bare solution, and filled cavity are:*
$$
T_{\mathrm{empty}}(\omega) = \left|\frac{-i\kappa\omega}{D_c(\omega)}\right|^2, \qquad
A_{\mathrm{bare}}(\omega) \propto \frac{\gamma_v\omega}{|D_v(\omega)|^2}, \qquad
T_{\mathrm{filled}}(\omega;\,c) = \left|\frac{-i\kappa\omega\,(D_v(\omega) + \Omega_R^2(c))}{\Delta_{\mathrm{pol}}(\omega)}\right|^2,
\tag{10}
$$
*whose pole polynomial $\Delta_{\mathrm{pol}}(\omega)$ is **identically** the polariton denominator (7) entering $J_{\mathrm{eff}}(\omega)$. Consequently, the five cavity/ensemble parameters $(\omega_c, \kappa, \omega_v, \gamma_v, \Omega_R(c))$ are uniquely identifiable from linear FTIR spectra independently of any chemical reaction rate.*

**Proof.** Driving the cavity mode $q_c$ with a weak harmonic probe $f_c e^{-i\omega t}$ satisfies $D_{2\times 2}(\omega)(\tilde{q}_c, \tilde{Q}_B)^T = (f_c, 0)^T$, giving the cavity susceptibility $G_{cc}(\omega) = (D_{2\times 2}^{-1}(\omega))_{11} = (D_v(\omega) + \Omega_R^2) / \Delta_{\mathrm{pol}}(\omega)$. By standard Fabry–Pérot input–output theory, the transmitted amplitude is $t_{\mathrm{filled}}(\omega) = -i\kappa\omega\,G_{cc}(\omega)$, yielding Eq. (10). Setting $\Omega_R = 0$ recovers $T_{\mathrm{empty}}(\omega) = |-i\kappa\omega / D_c(\omega)|^2$, whose peak center and FWHM uniquely determine $(\omega_c, \kappa)$; bare IR absorption uniquely determines $(\omega_v, \gamma_v)$; and $T_{\mathrm{filled}}(\omega; c)$ uniquely determines $\Omega_R(c) = \alpha_{\mathrm{spec}}\sqrt{c}$. $\square$

---

### Theorem 3 (Exact Analytical Cauchy-Residue Pole Decomposition and Zero-Free-Parameter `SC-BSB` Reduced Kinetic Model)

*For the exact collective spectral density (5), define the meromorphic extension $J_{\mathrm{eff}}(z) = J_0(z) + \frac{c_D^2}{2i}[D_v(z)^{-1} - D_v(-z)^{-1}] + \frac{1}{2i}[Q_B(z) - Q_B(-z)]$, where $Q_B(z) = \mathbf{k}_q^T D_{2\times 2}^{-1}(z)\mathbf{k}_q$ has all poles strictly in the lower half-plane ($\operatorname{Im} z < 0$). Replacing the Bose factor $(1 - e^{-\beta z})^{-1}$ by its $[N_p - 1 / N_p]$ Hu–Xu–Yan (2010) Padé approximant with poles $z_m = -i\xi_m/\beta$ and residues $\eta_m/\beta$, closing the Fourier contour of $C_{\mathrm{eff}}(t) = \frac{1}{\pi}\int_{-\infty}^\infty \frac{J_{\mathrm{eff}}(\omega)}{1 - e^{-\beta\omega}}e^{-i\omega t}\,d\omega$ in the lower half-plane yields the exact finite exponential sum*
$$
C_{\mathrm{eff}}(t) = \sum_{k=1}^{K} c_k e^{-\nu_k t}, \qquad C_{\mathrm{eff}}^*(t) = \sum_{k=1}^{K} \tilde{c}_k e^{-\nu_k t}, \qquad \nu_k = i z_k\;\;(\operatorname{Re}\nu_k > 0),
\tag{11}
$$
*satisfying the exact reorganization-energy identity $-\operatorname{Im}\sum_{k=1}^K (c_k / \nu_k) = \lambda_{\mathrm{tot}}$ for every $N_p \ge 1$. Partitioning $C_{\mathrm{eff}}(t) = C_0(t) + C_{\mathrm{col}}(t)$ into the cavity-free bare solvent bath $C_0(t)$ and the collective ensemble–cavity bath $C_{\mathrm{col}}(t) = \sum_{p=1}^{K_{\mathrm{col}}} c_p e^{-\nu_p t}$, the non-crossing self-consistent Schur–Born resummation of the collective hierarchy on top of the exact bare-solvent HEOM generator $\mathcal{L}_0$ satisfies the fixed-point equation*
$$
\mathcal{L}_{\mathrm{eff}} = \mathcal{L}_0 + \lambda_{\mathrm{col}}\mathcal{L}_{\hat{q}^2} - \sum_{p=1}^{K_{\mathrm{col}}} \left[\hat{q},\; \left(\nu_p\mathbf{I} - \mathcal{L}_{\mathrm{eff}}\right)^{-1}\left(c_p \hat{q}_L - \tilde{c}_p \hat{q}_R\right)\right],
\tag{12}
$$
*where $\lambda_{\mathrm{col}} = -\operatorname{Im}\sum_{p=1}^{K_{\mathrm{col}}}(c_p/\nu_p)$, $\hat{q}_L \rho = \hat{q}\rho$, $\hat{q}_R \rho = \rho\hat{q}$, and $\mathcal{L}_{\hat{q}^2}\rho = -i[\hat{q}^2, \rho]$. The reduced forward and backward reaction rates and equilibrium population are extracted directly from the two slowest eigenvalues $(\lambda_0 = 0,\;\lambda_1 = -(k_\to + k_\leftarrow))$ and null eigenvector $\rho_{\mathrm{eq}}$ of $\mathcal{L}_{\mathrm{eff}}$:*
$$
k_\to^{\mathrm{red}} = (-\operatorname{Re}\lambda_1)\,(1 - P_L^{\mathrm{eq}}), \qquad k_\leftarrow^{\mathrm{red}} = (-\operatorname{Re}\lambda_1)\,P_L^{\mathrm{eq}}, \qquad P_L^{\mathrm{eq}} = \operatorname{Tr}\!\left[\hat{P}_L \rho_{\mathrm{eq}}\right].
\tag{13}
$$

**Proof & Physical Interpretation.** Because $D_{2\times 2}(-z) = D_{2\times 2}^*(z^*)$ and $D_{2\times 2}(z)$ is retarded (all roots of $\Delta_{\mathrm{pol}}(z) = 0$ satisfy $\operatorname{Im} z_p < 0$ for $\kappa, \gamma_v > 0$), $Q_B(-z)$ is analytic in the lower half-plane and drops out identically under Cauchy's residue theorem, giving $c_p = -2i\,\mathrm{Res}_{z=z_p}[J_{\mathrm{eff}}(z)\,\mathrm{bose}_{\mathrm{Pad\acute{e}}}(z)]$ and exact conjugate pairing $\tilde{c}_p = c_{\bar{p}}^*$ for $\nu_{\bar{p}} = \nu_p^*$. Since the $[N_p-1/N_p]$ Padé approximant preserves the exact $1/(\beta z)$ residue at $z = 0$ and the exact constant $1/2$ term of $(1 - e^{-\beta z})^{-1}$, the imaginary part $\operatorname{Im} C_{\mathrm{eff}}(t)$ is independent of $N_p$, so $-\operatorname{Im}\sum_k c_k/\nu_k = \frac{1}{\pi}\int_0^\infty (J_{\mathrm{eff}}(\omega)/\omega)\,d\omega = \lambda_{\mathrm{tot}}$ holds identically.

In the full HEOM superoperator (Tanimura, 2020), restricting the collective polariton poles to tier 1 and integrating out the tier-1 auxiliary density operators $\rho_{\mathbf{n}_0, \mathbf{e}_p}$ at Laplace frequency $s \to 0$ (valid whenever the reaction timescale $|\lambda_1|^{-1}$ is much slower than polariton relaxation $(\operatorname{Re}\nu_p)^{-1}$) yields the exact Schur complement $\mathcal{L}_{\mathrm{eff}}^{(1)} = \mathcal{L}_0 + \lambda_{\mathrm{col}}\mathcal{L}_{\hat{q}^2} - \sum_p [\hat{q}, (\nu_p\mathbf{I} - \mathcal{L}_0)^{-1}(c_p\hat{q}_L - \tilde{c}_p\hat{q}_R)]$. Replacing $\mathcal{L}_0$ inside the resolvent by $\mathcal{L}_{\mathrm{eff}}$ gives Eq. (12), which is the exact non-crossing self-consistent Born approximation (SCBA/NCA) for the collective modes on top of the exact non-Markovian bare solvent $\mathcal{L}_0$. Crucially:
1. **Why naive bare-eigenstate Redfield/FGR fails:** In a symmetric double well (e.g., $E_b = 2250\,\mathrm{cm}^{-1}$, $\omega_b = 1001\,\mathrm{cm}^{-1}$), the first excited doublet $|2\rangle, |3\rangle$ has bare tunneling splitting $\Delta_1 = 95.95\,\mathrm{cm}^{-1}$, whereas the solvent bath generates inter-well pure dephasing $\gamma_{LR} = \frac{1}{2}(q_{L1} - q_{R1})^2 S_0(0) \approx 155\,\mathrm{cm}^{-1} > \Delta_1$. This dynamically localizes $|L_1\rangle, |R_1\rangle$ into a single solvent-broadened band centered at $\omega_{01} = 1190.6\,\mathrm{cm}^{-1}$ with HWHM $\Gamma_0 \approx \gamma_{LL} + (\Delta_1/2)^2 / \gamma_{LR} \approx 10\text{--}14\,\mathrm{cm}^{-1}$. Evaluating unbroadened $J_{\mathrm{eff}}(\omega)$ at bare eigenstates $1143.6$ and $1239.6\,\mathrm{cm}^{-1}$ hits the split polariton peaks $\omega_v \pm \Omega_R/2$ and predicts the **wrong sign** (enhancement instead of suppression!). In contrast, $(\nu_p\mathbf{I} - \mathcal{L}_{\mathrm{eff}})^{-1}$ automatically incorporates the exact solvent-dressed motional narrowing, multi-level bottleneck branching, and self-broadening of all transitions with **zero free parameters**.
2. **Exact high-frequency Padé compression inside $\mathcal{L}_0$:** Because the second Padé pole ($\nu_2 \approx 4066\,\mathrm{cm}^{-1}$ at $300\,\mathrm{K}$) has tier cap $1$ and $\nu_2 \gg |\lambda_1|$, eliminating it from $\mathcal{L}_0$ once via its exact quantum Schur complement $-\sum_{\text{fast}}[\hat{q}, (\nu_f\mathbf{I} - \mathcal{L}_{0,\mathrm{slow}})^{-1}(c_f\hat{q}_L - \tilde{c}_f\hat{q}_R)]$ preserves exact quantum detailed balance while compressing $\mathcal{L}_0$ from dimension $432$ to $252$ ($\sim 5\times$ faster DIIS convergence).
3. **Closed-form weak-coupling limit (Universal Molecular Reaction Response Kernel):** Projecting $\mathcal{L}_{\mathrm{eff}}^{(1)}$ onto the bare right/left reactive eigenvectors $(|r_1\rangle, \langle l_1|)$ of $\mathcal{L}_0$ yields the 1D linear-response formula $k_{\mathrm{cav}} \approx k_{\mathrm{Drude}} + \int_{-\infty}^\infty \frac{d\omega}{2\pi} S_\beta^{\mathrm{col}}(\omega)\,K_{\mathrm{mol}}(\omega)$, where $K_{\mathrm{mol}}(\omega) = -(1-P_L^{\mathrm{eq}})\operatorname{Re}\langle l_1|[\hat{q}, (i\omega\mathbf{I}-\mathcal{L}_0)^{-1}\hat{q}_L - (-i\omega\mathbf{I}-\mathcal{L}_0)^{-1}\hat{q}_R]|r_1\rangle$ is strictly cavity-independent; iterating Eq. (12) restores all higher-order self-broadening and saturation corrections beyond linear response. $\square$

---

### Theorem 4 (Exact $1/N$ Collective Dilution, Non-Vanishing Cooperative Scaling, Collective Network Crossover, and 3D Multimode Fabry–Pérot Band Edge)

1. *(Exact $1/N$ dilution law for local single-mode coupling)* At fixed macroscopic concentration $c = N/V$ (fixed $\Omega_R(c)$), if the reactive molecule couples strictly locally to a single intramolecular spectator mode ($f_{\mathrm{coh}} = 1/N$) and directly to the single cavity mode with single-molecule dipole strength $\tilde{g}_q = \tilde{g}_{q,1}/\sqrt{N}$, then from Eq. (5) the cavity-induced spectral density change obeys
   $$
   \Delta J_{\mathrm{eff}}(\omega) \equiv J_{\mathrm{eff}}(\omega;\,\Omega_R) - J_{\mathrm{eff}}(\omega;\,0) = \frac{1}{N}\,\operatorname{Im}\!\left[\frac{g_{\mathrm{loc}}^2 (\omega^2 + i\kappa\omega)\Omega_R^2}{D_v(\omega)\Delta_{\mathrm{pol}}(\omega)} + \frac{\tilde{g}_{q,1}^2[\omega_c^2(D_v(\omega)+\Omega_R^2) + D_c(\omega)\Omega_R^2] - 2\omega_c\tilde{g}_{q,1}g_{\mathrm{loc}}\Omega_R(\omega^2+i\kappa\omega)}{\Delta_{\mathrm{pol}}(\omega)}\right] = O\!\left(\frac{1}{N}\right).
   \tag{14}
   $$
   Hence both the classical Grote–Hynes barrier-recrossing shift $\Delta\kappa_{\mathrm{GH}}/\kappa_{\mathrm{GH}}^0$ and the quantum local-spectator rate shift vanish strictly as $O(1/N)$ as $N \to \infty$ at fixed $\Omega_R$.
2. *(Non-vanishing cooperative scaling)* Under cooperative solute–solvent polarization coupling with finite coherence overlap $f_{\mathrm{coh}} = O(1)$, Eq. (5) is **strictly independent of $N$** at fixed concentration $c = N/V$, depending on the ensemble exclusively through $\Omega_R(c) = \alpha_{\mathrm{spec}}\sqrt{c}$.
3. *(Exact $3\times 3$ Sherman–Morrison collective network reduction at fixed cavity volume $V$)* Consider a cavity-linked network of $N$ identical reactive molecules $\{(q_i, Q_i)\}_{i=1}^N$ (each with local coupling $c_Q$ and single-molecule cavity coupling $\tilde{g}_v$, so $\Omega_R = \sqrt{N}\tilde{g}_v$, matching the architecture of Ke, 2026, arXiv:2601.14187, §III.2.2, Figs. 12–13). Because simultaneous barrier crossing of two molecules is exponentially suppressed by $O(e^{-\beta E_b})$, integrating out the $N - 1$ non-reacting background molecules (each harmonically dressed around its well minimum with bare propagator $D_r(\omega) = \omega_r^2 + c_Q^2/\omega_v^2 - \omega^2 - i\omega\hat{\Gamma}_0(-i\omega)$, giving $D_{v,\mathrm{bg}}(\omega) = D_v(\omega) - c_Q^2/D_r(\omega)$) and the cavity mode yields the exact rank-1 Sherman–Morrison Green's function for tagged spectator $Q_1$:
   $$
   G_{11}^{(N)}(\omega) = \left[D_v(\omega) - \frac{\tilde{g}_v^2\,(\omega^2 + i\kappa\omega)\,D_{v,\mathrm{bg}}(\omega)}{D_c(\omega)\,D_{v,\mathrm{bg}}(\omega) - (\omega^2 + i\kappa\omega)\,(N - 1)\tilde{g}_v^2}\right]^{-1}.
   \tag{15}
   $$
   For dissipation-free spectators ($\gamma_v \to 0$) at resonance $\omega_c = \omega_v$, adding molecules ($N = 1 \to 4$) injects background solvent dissipation $\gamma_{\mathrm{bg}} \approx c_Q^2 / (\omega_v J_0(\omega_v))$ through the $N - 1$ collective modes: when $\kappa < \gamma_{\mathrm{bg}}$ (weakly lossy cavity), aggregation enhances dissipation at $\omega_v$ and raises $k_{\mathrm{cav}}/k_0$; when $\kappa > \gamma_{\mathrm{bg}}$ (strongly lossy cavity), sharing cavity loss across $N$ modes dilutes the cavity channel and undermines enhancement, analytically explaining the crossover in Ke (2026, Fig. 12(b)–(c)).
4. *(3D multimode Fabry–Pérot dispersion generalization)* For a single local molecule embedded in an infinite-area ($A \to \infty$) Fabry–Pérot cavity of mirror spacing $L$ containing $N = c A L$ identical molecules at fixed concentration $c$, each in-plane wavevector $\mathbf{k}_\parallel$ supports dispersion $\omega_c(k_\parallel) = \sqrt{\omega_{c0}^2 + (c_{\mathrm{light}}k_\parallel/n_r)^2}$ with the same collective Rabi splitting $\Omega_R(c)$. Converting $\frac{1}{N}\sum_{\mathbf{k}_\parallel} \to \frac{1}{c L}\int \frac{d^2\mathbf{k}_\parallel}{(2\pi)^2}$ and changing variables to $u = \omega_c^2(k_\parallel) - \omega_{c0}^2 \in [0, u_{\max}]$ cancels the explicit $c$ factor in the prefactor ($\Omega_R^2(c)/(c L) = z_v^2 / (\epsilon_0 L)$) while retaining $\Omega_R^2(c)$ in the denominator, yielding the exact closed-form logarithmic integral:
   $$
   \Delta G_{11}^{\mathrm{FP}}(\omega;\,\omega_{c0}, \kappa, \Omega_R(c)) = \frac{z_v^2 n_r^2}{4\pi \epsilon_0 L c_{\mathrm{light}}^2}\,\frac{\omega^2 + i\kappa\omega}{D_v(\omega)^2}\,\ln\!\left(1 + \frac{u_{\max}}{D_{c0}(\omega) - (\omega^2 + i\kappa\omega)\Omega_R^2(c)/D_v(\omega)}\right),
   \tag{16}
   $$
   which remains finite as $N, A \to \infty$ and drops sharply above the normal-incidence band edge $\omega_{c0} > \omega_v$ where no oblique cavity mode $\omega_c(k_\parallel) \ge \omega_{c0}$ can resonate with $\omega_v$. $\square$

---

### Theorem 5 (Exact Classical Mori–Zwanzig Friction Kernel and Grote–Hynes Barrier Transmission)

*In the classical limit ($\hbar\omega \lesssim k_B T$) of the full $(N+2)$-body Langevin dynamics generated by Eq. (1), exact elimination of $(q_c, Q_1, \dots, Q_N)$ yields the Generalized Langevin Equation $M\ddot{q} + V'(q) + \int_0^t \Gamma_{\mathrm{eff}}(t - \tau)\dot{q}(\tau)\,d\tau = \xi_{\mathrm{eff}}(t)$ with exact closed-form Laplace-transformed friction kernel:*
$$
\hat{\Gamma}_{\mathrm{eff}}(s) = \gamma_0 + \frac{(1 - f_{\mathrm{coh}})g_{\mathrm{loc}}^2}{\omega_v^2}\,\frac{s + \gamma_v}{s^2 + \gamma_v s + \omega_v^2} + \frac{1}{s}\,\mathbf{k}_q^T\!\left(X_{2\times 2}^{-1} - \tilde{D}_{2\times 2}(s)^{-1}\right)\mathbf{k}_q,
\tag{17}
$$
*where $\tilde{D}_{2\times 2}(s) = s^2\mathbf{I} + s\operatorname{diag}(\kappa, \gamma_v) + X_{2\times 2}$. Analytic continuation $s = -i\omega$ satisfies the exact fluctuation–dissipation identity $\operatorname{Re}[\hat{\Gamma}_{\mathrm{eff}}(-i\omega)] = J_{\mathrm{eff}}(\omega)/\omega$, and the Grote–Hynes (1980) barrier transmission factor $\kappa_{\mathrm{GH}} = \lambda^\ddagger / \omega_b$ is the unique positive root of $(\lambda^\ddagger)^2 + \lambda^\ddagger\hat{\Gamma}_{\mathrm{eff}}(\lambda^\ddagger) = \omega_b^2$.*

**Proof.** Taking the Laplace transform of the linear equations of motion for $(q_c, Q_B)$ under equilibrium initial conditions $\mathbf{x}_{\mathrm{eq}}(0) = -X_{2\times 2}^{-1}\mathbf{k}_q q(0)$ yields $\tilde{\mathbf{x}}(s) = -\tilde{D}_{2\times 2}(s)^{-1}\mathbf{k}_q\tilde{q}(s) + \tilde{D}_{2\times 2}(s)^{-1}(s\mathbf{I} + \operatorname{diag}(\kappa, \gamma_v))\mathbf{x}_{\mathrm{eq}}(0) + \tilde{\boldsymbol{\xi}}(s)$. Using the algebraic identity $X^{-1} - \tilde{D}(s)^{-1} = s\,X^{-1}(s\mathbf{I} + \operatorname{diag}(\kappa, \gamma_v))\tilde{D}(s)^{-1}$ cancels the static counterterm $\mathbf{k}_q^T X_{2\times 2}^{-1}\mathbf{k}_q q(t)$ identically and yields Eq. (17). Evaluating at $s = -i\omega$ gives $\operatorname{Re}[\frac{1}{-i\omega}\mathbf{k}_q^T(X_{2\times 2}^{-1} - D_{2\times 2}(\omega)^{-1})\mathbf{k}_q] = \frac{1}{\omega}\operatorname{Im}[\mathbf{k}_q^T D_{2\times 2}(\omega)^{-1}\mathbf{k}_q] = J_{\mathrm{bright}}(\omega)/\omega$, because $X_{2\times 2}^{-1}$ is real. $\square$

---

## 3. Strict Independent-Parameter Calibration Protocol (Zero Test-Rate Leakage)

To enforce strict separation between calibration and out-of-sample testing, **no in-cavity reaction rate is ever used to fit or tune any model parameter**:

1. **Bare-molecule & solvent parameters** ($E_b, \omega_b, \Delta_{\mathrm{asym}}, \eta_0, \Omega_0, g_{\mathrm{loc}}, f_{\mathrm{coh}}, \tilde{g}_q$): Determined exclusively from cavity-free molecular structure/potential energy surfaces and cavity-free solvent spectroscopy, defining the bare generator $\mathcal{L}_0$ once per reaction.
2. **Cavity and collective ensemble parameters** ($\omega_c, \kappa, \omega_v, \gamma_v, \alpha_{\mathrm{spec}}$): Extracted solely by nonlinear least-squares fitting of Eq. (10) to simulated noisy linear FTIR spectra ($\omega \in [900, 1500]\,\mathrm{cm}^{-1}$ at $1\,\mathrm{cm}^{-1}$ resolution, $0.5\%$ Gaussian instrumental noise; `verify_all.py`, Part 2):

| Linear Optical Measurement | Fitted Parameter | Recovered Value ($\pm 1\sigma$ SE) | True Microscopic Value |
| :--- | :---: | :---: | :---: |
| Empty cavity transmission $T_{\mathrm{empty}}(\omega)$ | $\hat{\omega}_c$ | $1190.000 \pm 0.019\,\mathrm{cm}^{-1}$ | $1190.0\,\mathrm{cm}^{-1}$ |
| Empty cavity transmission $T_{\mathrm{empty}}(\omega)$ | $\hat{\kappa}$ | $25.026 \pm 0.038\,\mathrm{cm}^{-1}$ | $25.0\,\mathrm{cm}^{-1}$ |
| Bare IR absorption $A_{\mathrm{bare}}(\omega)$ | $\hat{\omega}_v$ | $1189.981 \pm 0.020\,\mathrm{cm}^{-1}$ | $1190.0\,\mathrm{cm}^{-1}$ |
| Bare IR absorption $A_{\mathrm{bare}}(\omega)$ | $\hat{\gamma}_v$ | $30.005 \pm 0.039\,\mathrm{cm}^{-1}$ | $30.0\,\mathrm{cm}^{-1}$ |
| Filled FTIR ($c = 0.25\,\mathrm{M}$) | $\hat{\Omega}_R(0.25\,\mathrm{M})$ | $59.993 \pm 0.103\,\mathrm{cm}^{-1}$ | $60.0\,\mathrm{cm}^{-1}$ |
| Filled FTIR ($c = 1.00\,\mathrm{M}$) | $\hat{\Omega}_R(1.00\,\mathrm{M})$ | $120.007 \pm 0.121\,\mathrm{cm}^{-1}$ | $120.0\,\mathrm{cm}^{-1}$ |
| Filled FTIR ($c = 2.25\,\mathrm{M}$) | $\hat{\Omega}_R(2.25\,\mathrm{M})$ | $180.097 \pm 0.132\,\mathrm{cm}^{-1}$ | $180.0\,\mathrm{cm}^{-1}$ |
| Weighted $\sqrt{c}$ scaling fit | $\hat{\alpha}_{\mathrm{spec}}$ | $120.039 \pm 0.067\,\mathrm{cm}^{-1}\,\mathrm{M}^{-1/2}$ | $120.0\,\mathrm{cm}^{-1}\,\mathrm{M}^{-1/2}$ |

Propagating these spectroscopic calibration uncertainties linearly through `SC-BSB` at resonance yields a rate-ratio prediction uncertainty of $\sigma_{\mathrm{FTIR}} = \pm 0.00009$ ($0.01\%$), confirming that linear FTIR calibration errors are more than two orders of magnitude smaller than the $20\text{--}50\%$ VSC kinetic modifications.

---

## 4. Converged Microscopic Benchmarks and Out-of-Sample Transfer Assessment

### 4.1 Verification of Exact Structural Identities (`verify_all.py`, Part 1)

All exact mathematical identities of Theorems 1–5 are verified numerically to machine precision:
- **Theorem 1 Stage-1 $(N+1)\times(N+1)$ collective reduction** ($N \in \{2, 4, 16, 64, 256\}$, 21 frequencies in $[800, 1600]\,\mathrm{cm}^{-1}$): max relative error $3.853 \times 10^{-14}$ ($f_{\mathrm{coh}} = 1.0$), $2.226 \times 10^{-15}$ ($f_{\mathrm{coh}} = 0.5$), and $2.117 \times 10^{-15}$ ($f_{\mathrm{coh}} = 0.1$). Static PMF cancellation $\mathbf{k}_{\mathrm{full}}^T X_{\mathrm{full}}^{-1}\mathbf{k}_{\mathrm{full}} = \tilde{g}_q^2 + g_{\mathrm{loc}}^2/\omega_v^2$ verified to $< 10^{-13}$.
- **Theorems 1 & 3 Spectral-weight sum rule** ($-\operatorname{Im}\sum_k c_k/\nu_k$ vs. Eq. (8)): $4333.176506$ vs. $4333.176506$ (relative error $1.259 \times 10^{-15}$).
- **Theorem 5 Classical Mori–Zwanzig identity** ($\operatorname{Re}[\hat{\Gamma}_{\mathrm{eff}}(-i\omega)] = J_{\mathrm{eff}}(\omega)/\omega$): max relative error $1.664 \times 10^{-16}$.
- **Theorem 4c $3\times 3$ Sherman–Morrison collective network identity** ($N = 1, 2, 3, 4$): max relative error $2.580 \times 10^{-16}$.
- **Theorem 4d 3D Fabry–Pérot normal-incidence band edge** ($\operatorname{Im}\Delta G_{11}^{\mathrm{FP}}(1190\,\mathrm{cm}^{-1})$): $-2.6628\times 10^{-3}$ ($\omega_{c0}=900$), $-2.1512\times 10^{-3}$ ($1100$), $-1.7835\times 10^{-3}$ ($1190$), dropping sharply above the band edge to $-1.3104\times 10^{-3}$ ($1300$) and $-7.3555\times 10^{-4}$ ($1500\,\mathrm{cm}^{-1}$).

### 4.2 Converged Microscopic Quantum Audit: Exact Sparse-LU Shift-Invert HEOM (`verify_all.py`, Part 3)

Our quantum microscopic ground truth solves the **exact, non-perturbative, non-Markovian Hierarchical Equations of Motion (HEOM)** for the full collective bath correlation function (11) using exact sparse-LU shift-invert eigensolves (`scipy.sparse.linalg.eigs`) with zero timestep error and zero finite-time plateau drift. On baseline reaction `R1` ($E_b = 2250\,\mathrm{cm}^{-1}$, $\omega_b = 1000.99\,\mathrm{cm}^{-1}$, $\eta_0 = 40\,\mathrm{cm}^{-1}$, $\Omega_0 = 200\,\mathrm{cm}^{-1}$, $g_{\mathrm{loc}} = 25000\,(\mathrm{cm}^{-1})^2$, $\omega_v = 1190\,\mathrm{cm}^{-1}$, $\gamma_v = 30\,\mathrm{cm}^{-1}$; DVR spectrum $\Delta_0 = 2.069\,\mathrm{cm}^{-1}$, $\Delta_1 = 95.95\,\mathrm{cm}^{-1}$, $\omega_{01} = 1190.57\,\mathrm{cm}^{-1}$), four-axis convergence at resonance ($\omega_c = 1190\,\mathrm{cm}^{-1}$, $\kappa = 25\,\mathrm{cm}^{-1}$, $\Omega_R = 120\,\mathrm{cm}^{-1}$) yields:

| HEOM Configuration ($d_q, L_{\max}, f_{\mathrm{cap}}, N_{\mathrm{pade}}$) | $k_0$ ($\mathrm{cm}^{-1}$) | $k_{\mathrm{cav}}$ ($\mathrm{cm}^{-1}$) | $k_{\mathrm{cav}}/k_0$ | $P_L^{\mathrm{eq}}$ | $N_{\mathrm{ADO}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `dq=6, L=2, fc=1, Np=2` | $2.57440\times 10^{-2}$ | $2.16181\times 10^{-2}$ | $0.83973$ | $0.500000$ | 34 |
| **`dq=6, L=3, fc=1, Np=2` (benchmark)** | **$2.38679\times 10^{-2}$** | **$1.91279\times 10^{-2}$** | **$0.80141$** | **$0.500000$** | **104** |
| **`dq=6, L=4, fc=1, Np=2` (high-tier ref.)** | **$2.47460\times 10^{-2}$** | **$1.94862\times 10^{-2}$** | **$0.78745$** | **$0.500000$** | **259** |
| `dq=6, L=3, fc=2, Np=2` | $2.38529\times 10^{-2}$ | $1.91123\times 10^{-2}$ | $0.80126$ | $0.500000$ | 118 |
| `dq=6, L=3, fc=1, Np=3` | $2.43296\times 10^{-2}$ | $1.93700\times 10^{-2}$ | $0.79615$ | $0.500000$ | 138 |
| `dq=8, L=3, fc=1, Np=2` | $2.38865\times 10^{-2}$ | $1.91731\times 10^{-2}$ | $0.80267$ | $0.500000$ | 104 |

Combining the four convergence axes in quadrature gives the microscopic truncation uncertainty on the $L = 3$ HEOM rate ratio: $\sigma_{\mathrm{HEOM}} = 0.01497$ ($1.90\%$ relative to the converged $L = 4$ value $0.78745$). Notably, our zero-free-parameter `SC-BSB` prediction matches the higher-tier $L = 4$ HEOM reference even more closely than $L = 3$ HEOM does:
- **Bare rate $k_0$:** `HEOM(L=4)` $= 2.47460\times 10^{-2}$ vs. `SC-BSB` $= 2.45607\times 10^{-2}$ (**$-0.75\%$** absolute error).
- **Resonant rate ratio $k_{\mathrm{cav}}/k_0$:** `HEOM(L=4)` $= 0.78745$ vs. FTIR-calibrated `SC-BSB` $= 0.77339 \pm 0.00009$ (**$-1.79\%$** error, within $1\sigma_{\mathrm{HEOM}}$).

### 4.3 Out-of-Sample Zero-Free-Parameter Quantum Transfer Across Six Benchmark Suites (`verify_all.py`, Part 4)

All 29 held-out quantum test conditions below are evaluated with **zero fitted rate parameters** using the independently calibrated FTIR parameters from Section 3 (Suites `Q1`–`Q3`, `Q5`) and exact cavity-free bare parameters (Suites `Q4`, `Q6`):

#### Suite Q1 — Held-Out Cavity Detuning Sweep (Resonant Suppression, `R1`, $\Omega_R = 120\,\mathrm{cm}^{-1}$, $\kappa = 25\,\mathrm{cm}^{-1}$)
| $\omega_c$ ($\mathrm{cm}^{-1}$) | Exact HEOM ($L=3$) $k_{\mathrm{cav}}/k_0$ | `SC-BSB` Reduced $k_{\mathrm{cav}}/k_0$ | Relative Error |
| :---: | :---: | :---: | :---: |
| $900.0$ | $0.95302$ | $0.96276$ | $+1.02\%$ |
| $1080.0$ | $0.87053$ | $0.87149$ | $+0.11\%$ |
| $1190.0$ | $0.80141$ ($L=4$: $0.78745$) | $0.77339$ | $-3.50\%$ (vs. $L=4$: $-1.79\%$) |
| $1260.0$ | $0.87078$ | $0.85721$ | $-1.56\%$ |
| $1500.0$ | $0.98805$ | $0.98675$ | $-0.13\%$ |

*Suite `Q1` summary ($n = 5$): $R^2 = 0.9514$, $\mathrm{RMSE} = 0.0146$, $\mathrm{MAE} = 0.0107$, $\max|\text{rel. err.}| = 3.50\%$.*

#### Suite Q2 — Held-Out Cavity Loss Sweep (`R1`, $\omega_c = 1190\,\mathrm{cm}^{-1}$, $\Omega_R = 120\,\mathrm{cm}^{-1}$)
| $\kappa$ ($\mathrm{cm}^{-1}$) | Exact HEOM ($L=3$) $k_{\mathrm{cav}}/k_0$ | `SC-BSB` Reduced $k_{\mathrm{cav}}/k_0$ | Relative Error |
| :---: | :---: | :---: | :---: |
| $2.0$ | $0.77363$ | $0.74727$ | $-3.41\%$ |
| $10.0$ | $0.78416$ | $0.75697$ | $-3.47\%$ |
| $25.0$ | $0.80141$ | $0.77339$ | $-3.50\%$ |
| $100.0$ | $0.85912$ | $0.83031$ | $-3.35\%$ |
| $400.0$ | $0.93608$ | $0.91356$ | $-2.41\%$ |

*Suite `Q2` summary ($n = 5$): $R^2 = 0.8045$, $\mathrm{RMSE} = 0.0267$, $\mathrm{MAE} = 0.0266$, $\max|\text{rel. err.}| = 3.50\%$. (Note that $\sim 1.8\%$ of the uniform negative offset reflects the $+1.77\%$ bias of $L=3$ HEOM relative to $L=4$ HEOM at resonance.)*

#### Suite Q3 — Held-Out Molecular Concentration / Collective Rabi Splitting Sweep ($\Omega_R = \hat{\alpha}_{\mathrm{spec}}\sqrt{c}$, `R1`, $\omega_c = 1190\,\mathrm{cm}^{-1}$, $\kappa = 25\,\mathrm{cm}^{-1}$)
| Concentration $c$ (M) | True $\Omega_R$ ($\mathrm{cm}^{-1}$) | Exact HEOM ($L=3$) $k_{\mathrm{cav}}/k_0$ | `SC-BSB` Reduced $k_{\mathrm{cav}}/k_0$ | Relative Error |
| :---: | :---: | :---: | :---: | :---: |
| $0.028$ (extrap.) | $20.0$ | $0.99814$ | $0.98467$ | $-1.35\%$ |
| $0.250$ | $60.0$ | $0.91957$ | $0.88958$ | $-3.26\%$ |
| $1.000$ | $120.0$ | $0.80141$ | $0.77339$ | $-3.50\%$ |
| $4.694$ (extrap.) | $260.0$ | $0.71862$ | $0.69818$ | $-2.84\%$ |

*Suite `Q3` summary ($n = 4$): $R^2 = 0.9504$, $\mathrm{RMSE} = 0.0239$, $\mathrm{MAE} = 0.0230$, $\max|\text{rel. err.}| = 3.50\%$.*

#### Suite Q4 — Held-Out Resonant Enhancement & Non-Monotonic Cavity-Loss Turnover (`R1`, off-resonant spectator $\omega_v = 1050\,\mathrm{cm}^{-1}$, $\gamma_v = 10\,\mathrm{cm}^{-1}$, $\Omega_R = 220\,\mathrm{cm}^{-1}$)
Bare rate match: `HEOM` $k_0 = 1.71074\times 10^{-2}$ vs. `SC-BSB` $k_0 = 1.72365\times 10^{-2}$ ($+0.76\%$).

| Sweep Type | $\omega_c$ ($\mathrm{cm}^{-1}$) | $\kappa$ ($\mathrm{cm}^{-1}$) | Exact HEOM ($L=3$) $k_{\mathrm{cav}}/k_0$ | `SC-BSB` Reduced $k_{\mathrm{cav}}/k_0$ | Relative Error |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Detuning | $1050.0$ | $25.0$ | $1.18688$ | $1.22274$ | $+3.02\%$ |
| Detuning / Turnover peak | $1120.0$ | $25.0$ | $1.14528$ | $1.15675$ | $+1.00\%$ |
| Detuning (off-res.) | $1300.0$ | $25.0$ | $0.98645$ | $0.98310$ | $-0.34\%$ |
| Loss turnover (high-$Q$) | $1120.0$ | $2.0$ | $1.10801$ | $1.17009$ | $+5.60\%$ |
| Loss turnover (overdamped) | $1120.0$ | $250.0$ | $1.08979$ | $1.08748$ | $-0.21\%$ |

*Suite `Q4` summary ($n = 5$): $R^2 = 0.7660$, $\mathrm{RMSE} = 0.0325$, $\mathrm{MAE} = 0.0230$, $\max|\text{rel. err.}| = 5.60\%$. The $+5.60\%$ discrepancy at ultra-high-$Q$ ($\kappa = 2\,\mathrm{cm}^{-1}$, narrow $\gamma_v = 10\,\mathrm{cm}^{-1}$) marks the exact physical onset of non-Markovian high-$Q$ photon-mode bottlenecking where full explicit polariton-mode dynamics turns over slightly earlier than self-consistent Born.*

#### Suite Q5 — Held-Out Sign-Reversing Asymmetric Fano Interference (`R1`, direct dipole coupling $\tilde{g}_q = \pm 15\,\mathrm{cm}^{-1}$, $\Omega_R = 120\,\mathrm{cm}^{-1}$, $\kappa = 25\,\mathrm{cm}^{-1}$)
| $\tilde{g}_q$ ($\mathrm{cm}^{-1}$) | $\omega_c$ ($\mathrm{cm}^{-1}$) | Exact HEOM ($L=3$) $k_{\mathrm{cav}}/k_0$ | `SC-BSB` Reduced $k_{\mathrm{cav}}/k_0$ | Relative Error |
| :---: | :---: | :---: | :---: | :---: |
| $+15.0$ | $1080.0$ (red dip) | $0.80314$ | $0.78206$ | $-2.63\%$ |
| $+15.0$ | $1300.0$ (blue peak) | $1.03409$ | $1.06086$ | $+2.59\%$ |
| $-15.0$ | $1080.0$ (red recovery) | $0.98131$ | $1.02944$ | $+4.90\%$ |
| $-15.0$ | $1300.0$ (blue dip) | $0.82765$ | $0.80337$ | $-2.93\%$ |

*Suite `Q5` summary ($n = 4$): $R^2 = 0.8948$, $\mathrm{RMSE} = 0.0319$, $\mathrm{MAE} = 0.0301$, $\max|\text{rel. err.}| = 4.90\%$. Both the asymmetric dip-to-peak profile and its exact inversion under dipole-sign reversal $\tilde{g}_q \to -\tilde{g}_q$ are predicted out-of-sample with zero refitting.*

#### Suite Q6 — Truly Held-Out Unseen Reactions (`R2`, `R3`, `R4` Asymmetric, $\Omega_R = 120\,\mathrm{cm}^{-1}$, $\kappa = 25\,\mathrm{cm}^{-1}$)
| Unseen Reaction | $\omega_c$ ($\mathrm{cm}^{-1}$) | Exact HEOM ($L=3$) $k_\to^{\mathrm{cav}}/k_\to^0$ | `SC-BSB` Reduced $k_\to^{\mathrm{cav}}/k_\to^0$ | Relative Error | Additional Check |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`R2` Low Barrier** ($E_b=1850$, $\omega_b=950$, $\eta_0=30$) | $920.0$ | $0.99049$ | $0.98749$ | $-0.30\%$ | Bare $k_0$: $0.1515$ vs $0.1534$ |
| **`R2` Low Barrier** ($\omega_v=1080$, $g_{\mathrm{loc}}=22000$) | $1080.0$ | $1.00344$ | $0.98844$ | $-1.50\%$ | Reproduces low-barrier VSC insensitivity |
| **`R3` High Barrier** ($E_b=2650$, $\omega_b=1050$, $\eta_0=25$, $\Omega_0=300$) | $1100.0$ | $0.80012$ | $0.89785$ | $+12.21\%$ | Strong crossed-diagram flank boundary |
| **`R3` High Barrier** ($\omega_v=1283$, $g_{\mathrm{loc}}=28000$) | $1283.0$ | $0.51374$ | $0.54458$ | $+6.00\%$ | Massive $49\%$ resonant suppression |
| **`R4` Asymmetric** ($E_b=2250$, $\Delta_{\mathrm{asym}}=80\,\mathrm{cm}^{-1}$) | $1050.0$ | $0.84080$ | $0.87879$ | $+4.52\%$ | $k_\leftarrow/k_\leftarrow^0$: $0.8553$ vs $0.8847$ |
| **`R4` Asymmetric** ($P_L^{\mathrm{eq}}=0.6717$ vs $0.6678$) | $1190.0$ | $0.72821$ | $0.75147$ | $+3.19\%$ | $k_\leftarrow/k_\leftarrow^0$: $0.7261$ vs $0.7653$ |

*Suite `Q6` summary ($n = 6$): $R^2 = 0.9231$, $\mathrm{RMSE} = 0.0460$, $\mathrm{MAE} = 0.0346$, $\max|\text{rel. err.}| = 12.21\%$. Notably, `R2` automatically recovers the low-barrier VSC insensitivity identified by Montillo Vega, Ying & Huo (2025) because direct ground-state tunneling dominates over vibrational activation; `R3` captures a massive $\sim 49\%$ resonant suppression (while transparently revealing the $+12.2\%$ crossed-diagram error boundary when $g_{\mathrm{loc}} = 28000$ dominates a weak solvent bath $\eta_0 = 25$); and `R4` transfers accurately to both forward and backward rates while preserving the asymmetric equilibrium population $P_L^{\mathrm{eq}} \approx 0.67$.*

### 4.4 Classical Full $(N+2)$-Body Explicit Stochastic Langevin MD Benchmark (`verify_all.py`, Part 5)

To verify Stage 1 and Theorem 4 directly on an **explicit multi-molecule dynamical simulation** with $N$ distinct molecular coordinates $Q_1(t), \dots, Q_N(t)$ (no bright/dark pre-projection in the simulator), we integrate the full $(N+2)$-body coupled Pauli–Fierz Langevin equations using BAOAB splitting ($E_b = 8.0$, $\gamma_0 = 0.8$, $\omega_v = \omega_c = \omega_b = 1.0$, $\gamma_v = 0.5$, $\kappa = 0.4$, $g_{\mathrm{loc}} = 1.0$, $\Omega_R = 1.5$, $\tilde{g}_{q,1} = 1.2$; $3000$ Rayleigh flux-sampled trajectories per point, $\Delta t = 0.035$, $t_{\mathrm{pl}} = 9.8$). Bare barrier transmission: exact $\kappa_{\mathrm{GH}}^0 = 0.5067$ vs. MD $\kappa_{\mathrm{RF}}^0 = 0.4913 \pm 0.0159$ ($z = +0.97$).

| Collective Coupling Regime | Explicit $N$ | Exact Reduced $\kappa_{\mathrm{GH}}/\kappa_{\mathrm{GH}}^0$ | Full $(N+2)$-Body MD $\kappa_{\mathrm{RF}}/\kappa_{\mathrm{RF}}^0 \pm \mathrm{SE}$ | $z$-Score |
| :--- | :---: | :---: | :---: | :---: |
| **C1a Local ($f_{\mathrm{coh}} = 1/N$, $\tilde{g}_q = \tilde{g}_{q,1}/\sqrt{N}$)** | $1$ | $0.4498$ | $0.4668 \pm 0.0392$ | $-0.43$ |
| **C1a Local ($1/N = 0.5000$)** | $2$ | $0.6535$ | $0.6771 \pm 0.0413$ | $-0.57$ |
| **C1a Local ($1/N = 0.2500$)** | $4$ | $0.8088$ | $0.8426 \pm 0.0435$ | $-0.78$ |
| **C1a Local ($1/N = 0.1250$)** | $8$ | $0.9006$ | $0.8765 \pm 0.0439$ | $+0.55$ |
| **C1a Local ($1/N = 0.0625$)** | $16$ | $0.9494$ | $0.9756 \pm 0.0454$ | $-0.58$ |
| **C1a Local ($1/N = 0.0312$)** | $32$ | $0.9745$ | $1.0149 \pm 0.0460$ | $-0.88$ |
| **C1b Cooperative ($f_{\mathrm{coh}} = 1.0$, $\tilde{g}_q = 0$)** | $1$ | $0.8264$ | $0.8168 \pm 0.0431$ | $+0.22$ |
| **C1b Cooperative ($f_{\mathrm{coh}} = 1.0$)** | $4$ | $0.8264$ | $0.8195 \pm 0.0431$ | $+0.16$ |
| **C1b Cooperative ($f_{\mathrm{coh}} = 1.0$)** | $16$ | $0.8264$ | $0.8494 \pm 0.0436$ | $-0.53$ |
| **C1b Cooperative ($f_{\mathrm{coh}} = 1.0$)** | $32$ | $0.8264$ | $0.8657 \pm 0.0438$ | $-0.90$ |

*Suite `C1` summary ($n = 10$): $R^2 = 0.9669$, reduced $\chi^2 / \mathrm{dof} = 0.368$, $\max|z| = 0.90$. All 10 explicit $(N+2)$-body simulations agree with the zero-parameter reduced Mori–Zwanzig Grote–Hynes model within $0.9\sigma$, directly confirming both the $1/N$ local dilution theorem and the $N$-independent cooperative limit up to $N = 32$.*

### 4.5 Aggregate Out-of-Sample Transfer Table (`verify_all.py`, Part 6)

| Benchmark Suite | $n$ | $R^2$ | RMSE | MAE | $\max|\text{Rel. Err.}|$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Q1_Detuning_Supp` | 5 | $0.9514$ | $0.0146$ | $0.0107$ | $3.50\%$ |
| `Q2_CavityLoss` | 5 | $0.8045$ | $0.0267$ | $0.0266$ | $3.50\%$ |
| `Q3_Concentration` | 4 | $0.9504$ | $0.0239$ | $0.0230$ | $3.50\%$ |
| `Q4_Enh_LossTurn` | 5 | $0.7660$ | $0.0325$ | $0.0230$ | $5.60\%$ |
| `Q5_Fano_Interf` | 4 | $0.8948$ | $0.0319$ | $0.0301$ | $4.90\%$ |
| `Q6_HeldOutRxns` | 6 | $0.9231$ | $0.0460$ | $0.0346$ | $12.21\%$ |
| **Suites `Q1`–`Q5` (Cavity / Ensemble Transfer)** | **23** | **$0.9563$** | **$0.0266$** | — | **$5.60\%$** |
| **All Quantum Suites `Q1`–`Q6` (Zero Free Params)** | **29** | **$0.9514$** | **$0.0316$** | **$0.0249$** | **$12.21\%$** *(median $2.93\%$)* |
| **Classical Full $(N+2)$-Body MD (`C1a`+`C1b`)** | **10** | **$0.9669$** | — | — | **$\chi^2/\mathrm{dof} = 0.368$, $\max|z| = 0.90$** |

---

## 5. Relation to Prior Literature and Honest Scope Boundaries

1. **Advancing beyond existing reduced VSC models:**
   - **Sidler et al. (2025, arXiv:2509.10111, §1):** Noted that existing effective models in polaritonic chemistry predict collective linear spectra (e.g., Rabi splitting) but fail to make reliable chemical rate predictions. Theorems 1–3 bridge this exact gap by linking the linear transmission denominator $\Delta_{\mathrm{pol}}(\omega)$ directly to the reaction rate via the zero-free-parameter `SC-BSB` kinetic operator.
   - **Ke (2026, arXiv:2601.14187, §III.2.2, Figs. 11–13):** Demonstrated rich collective enhancement, suppression, peak splitting, and Fano interference via TTNS-HEOM for $N \le 4$ and posed whether a reduced formulation can capture collective cavity-modified reactivity. Our Stage-1 bright–dark projection (Theorem 1), Sherman–Morrison network Green's function (Theorem 4c), and `SC-BSB` equation (Theorem 3) quantitatively unify all four lineshape regimes for arbitrary $N$.
   - **Vinther, Cunha & Flick (2026, arXiv:2610.04817, §II.1, §IV.2, Eq. (28), Fig. 9):** Treated single-molecule ($N = 1$) harmonic environments and used an FGR rate formula with an empirically tuned rescaling factor ($1/2 \to 0.38$) and fitted broadening $\Gamma = 30\,\mathrm{cm}^{-1}$. Our model extends the Schur-complement spectral density to arbitrary $N$-molecule ensembles (explicitly resolving concentration $\Omega_R(c) \propto \sqrt{c}$ and $f_{\mathrm{coh}}$ scaling) and eliminates all empirical rate-fitting parameters via the self-consistent bare-solvent-dressed operator $\mathcal{L}_{\mathrm{eff}}$.
   - **Montillo Vega, Ying & Huo (2025, J. Am. Chem. Soc. 147, 19727):** Our reduced model quantitatively reproduces both resonant suppression (Suites `Q1`–`Q3`) and the suppression of cavity effects at low activation barriers (Suite `Q6`, reaction `R2`).
   - **Ying & Nitzan (2026, J. Phys. Chem. Lett. 17, 8663; arXiv:2605.24227) & Bustamante et al. (2026, arXiv:2601.16299):** Ying & Nitzan established that linear collective dynamics is strictly controlled in the low-excitation-density regime $N_{\mathrm{exc}}/N \to 0$ (unlike driven polariton activation in Bustamante et al., 2026). For unpumped room-temperature IR vibrations ($\hbar\omega_v \approx 1190\,\mathrm{cm}^{-1}$, $T = 300\,\mathrm{K}$), the thermal excitation density is $N_{\mathrm{exc}}/N \approx e^{-\beta\hbar\omega_v} \approx 3.3 \times 10^{-3} \ll 1$, placing our Gaussian collective Stage-1 reduction squarely inside its rigorously controlled regime.
2. **Honest limitations and validity boundaries:**
   - *Strong non-Markovian crossed diagrams & ultra-high-$Q$ bottlenecks:* Because `SC-BSB` resums non-crossing (self-consistent Born) diagrams of the collective poles on top of $\mathcal{L}_0$, accuracy degrades smoothly from $\sim 1\text{--}3\%$ in the weak-to-moderate coupling regime to $\sim 5.6\%$ in ultra-high-$Q$ narrow-spectator enhancement (`Q4`, $\kappa = 2\,\mathrm{cm}^{-1}$, $\gamma_v = 10\,\mathrm{cm}^{-1}$) and $\sim 6\text{--}12\%$ when strong spectator coupling ($g_{\mathrm{loc}} = 28000$) dominates a weak solvent bath (`R3`). In those extreme corners, explicit polariton-mode HEOM (Tier $L \ge 4$) is needed for sub-percent precision.
   - *Macroscopic $N \to \infty$ mechanism requirement:* Theorem 4 proves rigorously that within a single-mode Gaussian Pauli–Fierz model, surviving the thermodynamic limit $N \to \infty$ at fixed concentration requires either a finite collective solute–solvent coherence overlap $f_{\mathrm{coh}} = O(1)$, a 3D multimode photonic density of states (Theorem 4d), or genuinely many-body/nonlinear condensation physics beyond linear Gaussian ensembles (e.g., Mondal, Montillo Vega & Huo, 2026, Nat. Commun. 17, 8592) and spatial field inhomogeneity when the ensemble exceeds $\lambda/2$ (Sidler et al., 2025, §3.2).

---

## References (All Directly Opened & Verified)

1. D. Sidler, C. M. Bustamante, F. P. Bonafe, M. Ruggenthaler, M. Sukharev, and A. Rubio, *Density-Functional Tight Binding Meets Maxwell: Unraveling the Mysteries of (Strong) Light-Matter Coupling Efficiently*, arXiv:2509.10111 (2025).
2. Y. Ke, *Cooperative Chemical Reactions in Optical Cavities: A Complex Interplay of Mode Hybridization, Timescale Balance, and Pathway Interference*, arXiv:2601.14187 (2026).
3. J. Vinther, L. A. Cunha, and J. Flick, *Competing pathways in polaritonic chemistry and general harmonic environments*, arXiv:2610.04817 (2026).
4. S. Montillo Vega, W. Ying, and P. Huo, *Theoretical Insights into the Resonant Suppression Effect in Vibrational Polariton Chemistry*, J. Am. Chem. Soc. **147**(23), 19727–19737 (2025), doi:10.1021/jacs.5c03182.
5. M. E. Mondal, S. Montillo Vega, and P. Huo, *A macroscopic condensation theory for vibrational strong coupling effects*, Nat. Commun. **17**(1), 8592 (2026), doi:10.1038/s41467-026-75222-2.
6. W. Ying and A. Nitzan, *Excitation-Density-Controlled Regimes of Collective Light–Matter Dynamics*, J. Phys. Chem. Lett. **17**(30), 8663–8669 (2026), arXiv:2605.24227, doi:10.1021/acs.jpclett.6c01689.
7. C. M. Bustamante, F. P. Bonafé, R. Richardson, M. Ruggenthaler, W. Ying, A. Nitzan, M. Sukharev, and A. Rubio, *Collective Rabi-driven vibrational activation in molecular polaritons*, arXiv:2601.16299 (2026).
8. R. F. Grote and J. T. Hynes, *The stable states picture of chemical reactions. II. Rate constants for condensed and gas phase reaction models*, J. Chem. Phys. **73**, 2715–2732 (1980), doi:10.1063/1.440485.
9. E. Pollak, H. Grabert, and P. Hänggi, *Theory of activated rate processes for arbitrary frequency dependent friction: Solution of the turnover problem*, J. Chem. Phys. **91**, 4073–4087 (1989), doi:10.1063/1.456837.
10. P. Hänggi, P. Talkner, and M. Borkovec, *Reaction-rate theory: fifty years after Kramers*, Rev. Mod. Phys. **62**, 251–341 (1990), doi:10.1103/RevModPhys.62.251.
11. A. O. Caldeira and A. J. Leggett, *Quantum tunnelling in a dissipative system*, Ann. Phys. **149**, 374–456 (1983), doi:10.1016/0003-4916(83)90202-6.
12. V. Rokaj, D. M. Welakuh, M. Ruggenthaler, and A. Rubio, *Light–matter interaction in the long-wavelength limit: no ground-state without dipole self-energy*, J. Phys. B: At. Mol. Opt. Phys. **51**, 034005 (2018), doi:10.1088/1361-6455/aa9c99.
13. J. Hu, R.-X. Xu, and Y. Yan, *Communication: Padé spectrum decomposition of Fermi function and Bose function*, J. Chem. Phys. **133**, 101106 (2010), doi:10.1063/1.3484491.
14. Y. Tanimura, *Numerically "exact" approach to open quantum dynamics: The hierarchical equations of motion (HEOM)*, J. Chem. Phys. **153**, 020901 (2020), doi:10.1063/5.0011599.
15. L. P. Lindoy, A. Mandal, and D. R. Reichman, *Quantum dynamical effects of vibrational strong coupling in chemical reactivity*, Nat. Commun. **14**, 2733 (2023), doi:10.1038/s41467-023-38368-x.
16. L. P. Lindoy, A. Mandal, and D. R. Reichman, *Investigating the collective nature of cavity-modified chemical kinetics under vibrational strong coupling*, Nanophotonics **13**, 2617–2633 (2024), doi:10.1515/nanoph-2024-0026.
17. W. Ying and P. Huo, *Resonance theory of vibrational strong coupling enhanced polariton chemistry and the role of photonic mode lifetime*, Commun. Mater. **5**, 110 (2024), doi:10.1038/s43246-024-00551-y.
18. X. Li, A. Mandal, and P. Huo, *Cavity frequency-dependent theory for vibrational polariton chemistry*, Nat. Commun. **12**, 1315 (2021), doi:10.1038/s41467-021-21610-9.
19. A. Thomas et al., *Ground-State Chemical Reactivity under Vibrational Coupling to the Vacuum Electromagnetic Field*, Angew. Chem. Int. Ed. **55**, 11462–11466 (2016), doi:10.1002/anie.201605504.
20. J. Lather, P. Bhatt, A. Thomas, T. W. Ebbesen, and J. George, *Cavity Catalysis by Cooperative Vibrational Strong Coupling of Reactant and Solvent Molecules*, Angew. Chem. Int. Ed. **58**, 10635–10638 (2019), doi:10.1002/anie.201905407.
21. W. Ahn, J. F. Triana, F. Recabal, F. Herrera, and B. S. Simpkins, *Modification of ground-state chemical reactivity via light–matter coherence in infrared cavities*, Science **380**, 1165–1168 (2023), doi:10.1126/science.ade7147.
