# PC-006660: Observable-Dependent Convergence with Reduced Mass and Frequency Ratios in Kinetic Reconnection Simulations

**Verdict:** **Complete four-class analytical and full-PIC convergence classification.** At fixed dimensionless upstream plasma parameters ($\beta_e$, $T_i/T_e$, $b_g$, $L_x/d_i$, $L_z/d_i$, $\lambda_0/d_i$), reducing the proton-to-electron mass ratio $\mu \equiv m_i/m_e < 1836$ and/or the electron plasma-to-cyclotron frequency ratio $\tau \equiv \omega_{pe}/\Omega_{ce} < \tau_{\mathrm{phys}}$ does **not** shift all reconnection observables uniformly. Instead, all reconnection exhaust, electron-diffusion-region (EDR), and kinetic/Debye-scale fluctuation-power observables partition cleanly into **four distinct convergence classes** with explicit tolerance boundaries $\mathcal{R}_{\mathcal{O}}(\varepsilon)$ ($\varepsilon \in \{5\%, 10\%, 20\%\}$), exact rescaling transfer factors, and mandatory numerical-error controls.

## Summary of Main Results

1. **Exact Dimensionless Vlasov–Maxwell Hierarchy & Electric-Field Power Bridge (Theorem 1):** At fixed $(\beta_e, T_i/T_e)$, every scale ratio separates algebraically as $d_i/d_e = v_{Ae}/v_{Ai} = \sqrt{\mu}$, $v_{te}/v_{Ai} = \sqrt{\mu\beta_e/2}$, $v_{te}/c = \lambda_{De}/d_e = \sqrt{\beta_e/2}/\tau$, and $v_{Ai}/c = 1/(\tau\sqrt{\mu})$. Because $U_B = B_0^2/(2\mu_0) \equiv \frac{1}{2}n_0 m_e v_{Ae}^2$, electrostatic fluctuation power obeys the exact identity
   $$\frac{\langle|\delta\mathbf{E}|^2\rangle}{(B_0 v_{Ai})^2} = 2\tau^2\mu\,\frac{W_E}{U_B}, \qquad \frac{\langle|\delta\mathbf{E}|^2\rangle}{(B_0 v_{Ae})^2} = 2\tau^2\,\frac{W_E}{U_B},$$
   linking magnetic-energy fractions $W_E/U_B$ directly to ion- and electron-Alfvén normalized electric fields.
2. **Macroscopic Rate & Ion Exhaust vs. Electron Exhaust Dichotomy (Theorems 2–3):**
   - **Class I (Macroscopic Rate & Ion Exhaust):** Normalized reconnection rate $R = E_R/(B_0 v_{Ai})$ and peak ion outflow $u_{ix,\max}/v_{Ai}$ converge with error $\lesssim 0.55\,\mu^{-1/2} + 0.15\,\tau^{-2}$, requiring only $\mu \ge 31, \tau \ge 1.2$ (marginal) or $\mu \ge 121, \tau \ge 1.7$ (joint) for $10\%$ tolerance.
   - **Class II vs. Class IV (Electron Exhaust):** The intrinsic $v_{Ae}$-normalized electron jet $u_{ex,\max}/v_{Ae}$ and EDR thickness $\delta_e/d_e$ converge once $\mu \ge 100\text{--}169$ and $\tau \ge 3.0\text{--}4.5$ ($10\%$, avoiding relativistic Lorentz-factor capping at $v_{Ae}/c = 1/\tau$), whereas $u_{ex,\max}/v_{Ai} \propto \sqrt{\mu}$ and inner EDR length $\Delta x_{\mathrm{EDR}}/d_i \propto \mu^{-3/8}$ (Shay et al. 2007) never converge unrescaled ($\mu \ge 1488$ for $10\%$ in $u_{ex}/v_{Ai}$).
3. **EDR Kinetic, LHDI, Whistler, and Debye-Scale Fluctuation Laws (Theorem 4):**
   - **Whistler Accidental Cancellation:** Exact perturbation expansion of the cold-plasma whistler frequency yields $\Delta\omega/\omega_{\mathrm{phys}} = -\mu^{-1}[1+(k d_e)^{-2}] + \tau^{-2}[1+(k d_e)^{-2}]^{-1}$, exposing a deceptive single-$k$ cancellation curve $\mu/\tau^2 = [1+(k d_e)^{-2}]^2$ ($= 4$ at $k d_e = 1$, where $(\mu=64, \tau=4)$ hits $0.046\%$ error while failing by $12.32\%$ at $k d_e = 0.3$).
   - **LHDI Frequency Collapse & SNR Wall:** $\omega_{LH}/\Omega_{ci} = \sqrt{\mu/(1+\tau^{-2})}$ collapses at $\tau \lesssim 1$, while $\langle|\delta E_{\mathrm{LHDI}}|^2\rangle/(B_0 v_{Ai})^2 \propto \mu\,\tau^2/(1+\tau^2)$ and anomalous drag $D_{\mathrm{anom}}/(B_0 v_{Ai})$ scale strongly with $\mu$, producing the $4.5\text{--}75\times$ underestimate at reduced $\mu$ (confirming Ng et al. 2024). Simultaneously, $W_E^{\mathrm{LHDI}}/U_B \propto (1+\tau^2)^{-1}$ imposes a sharp PIC noise wall $\mathrm{SNR}_{\mathrm{LHDI}} \propto N_{\mathrm{ppc}}/(1+\tau^2)$.
   - **Debye-Scale EDR Geometric & Convective Cutoff:** Because $\lambda_{\max}/d_e = 2\pi\alpha_e/\tau$, reducing $\tau$ inflates Debye modes until they exceed $L_{\mathrm{EDR}}$. In a $L_x = 4\,d_e$ EDR at physical $\mu = 1836$, $\tau = 1$ collapses both two-stream ($1.3\%$) and Buneman ($0.45\%$) wave energy to thermal noise; $\tau \in [2,4]$ suffers spurious $+70\text{--}140\%$ few-mode box-resonance overshoot; continuum convergence of $W_E^{\mathrm{Debye}}/U_B$ (**Class III**) requires $\tau \ge 8$ ($10\%$) or $\tau \ge 12$ ($5\%$), plus $\mu \ge 64\text{--}100$ for Buneman.
   - **Independent Numerical-Error Control:** Pushing 1st-order CIC to $\Delta x/\lambda_{De} \gtrsim 8\text{--}10$ triggers finite-grid instability (FGI, destroying reconnection at $\tau=8$), whereas 2nd-order TSC (`--order 2`) cuts energy drift by $>10\text{--}16\times$ and restores exact physical reconnection across high $\tau$ and $\mu = 100$.
4. **Explicit $(\mu, \tau)$ Tolerance Regions & Rescaling Protocol (Theorem 5):** Tabulated exact acceptance thresholds across Magnetotail ($\tau_{\mathrm{phys}}=10$), Magnetopause ($\tau_{\mathrm{phys}}=50$), and MRX laboratory ($\tau_{\mathrm{phys}}=125$) references for $\varepsilon \in \{5\%, 10\%, 20\%\}$, verified against exact kinetic Vlasov–Maxwell dispersion roots and a three-solver, **116-run** charge-conserving C++17 PIC campaign spanning up to physical $\mu = 1836$ and $\tau = 50$.

## Contents

- [`proof.md`](proof.md): Complete analytical proofs (Theorems 1–5), exact dispersion tables, numerical-error control matrix, full 2D3V GEM + 2D3V LHDI + 1D3V EDR PIC campaign tables, and practical decision protocol.
- [`pic2d_rec.cpp`](pic2d_rec.cpp): Self-contained C++17/OpenMP 2D3V relativistic electromagnetic Yee–Boris PIC reconnection code with exact Esirkepov charge conservation (`--order 1` CIC and `--order 2` TSC).
- [`pic2d_lhdi.cpp`](pic2d_lhdi.cpp): Self-contained C++17/OpenMP 2D3V relativistic electromagnetic cross-field LHDI current-layer PIC solver with matched noise controls and cross-spectral anomalous drag diagnostics.
- [`pic1d_edr.cpp`](pic1d_edr.cpp): Self-contained C++17 1D3V relativistic electrostatic Esirkepov-TSC PIC solver for EDR Buneman and electron two-stream Debye-scale turbulence up to physical $\mu=1836, \tau=50$.
- [`scan_data.json`](scan_data.json): Complete machine-readable archive of all campaign PIC runs (numerical controls, matched noise controls, antiparallel and guide-field GEM scans, 2nd-order TSC FGI-elimination runs, physical-ratio LHDI scans, and physical-ratio EDR Debye scans).
- [`verify_all.py`](verify_all.py): Standard-library-only verification suite (self-contained Weideman Faddeeva $w(z)$ dispersion solver, all analytical theorems, dataset regression & scaling checks, tolerance-region computation, and live C++17 compilation + execution of all three PIC solvers).
- [`verification_output.txt`](verification_output.txt): Complete captured stdout of `python3 -B verify_all.py`.
- [`log.md`](log.md): Chronological research, solver-engineering, and diagnostic verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory exported directly from the session log.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksum manifest of all committed files.

## Reproducing the Verification

Requires `python3` (standard library only) and `g++` (C++17 with OpenMP):

```bash
shasum -a 256 -c SHA256SUMS
python3 -B verify_all.py
```

## License

Code (`*.cpp`, `*.py`) is licensed under Apache-2.0; text and data (`*.md`, `*.txt`, `*.json`, `*.jsonl`) are licensed under CC BY 4.0.
