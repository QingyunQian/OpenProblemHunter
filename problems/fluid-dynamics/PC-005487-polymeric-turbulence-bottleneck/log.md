# Research and Verification Log — PC-005487

## 1. Literature Audit and Exact Benchmark Extraction
- Opened and verified the complete source and vector figures of Chiarini, Singh & Rosti (`arXiv:2507.21510`) alongside Singh & Rosti (`arXiv:2309.14752`), Chiarini et al. (`arXiv:2502.00659`, `arXiv:2410.03237`), Garg & Rosti (`arXiv:2507.16789`), Rosti, Perlekar & Mitra (`arXiv:2111.11224`), and Frisch et al. (`arXiv:0803.4269`, `arXiv:1206.0948`).
- Discovered that the concluding paragraph of `arXiv:2507.21510` explicitly poses the open question of how polymers modulate high-$k$ incomplete thermalization based on Fig. 3(c) ($\mathrm{De} = 1, 3, 9$ at $Re_\lambda = 460$).
- Extracted exact vector polyline coordinates directly from `Paper_Fig1.pdf`, `Paper_Fig3.pdf`, and `budget_460_De{0,1,3,9}` (`0.0000 dex` axis calibration error), revealing three critical facts:
  1. The compensated bump changes from $+24.5\%$ ($\mathrm{De}=0$, $k^{5/3}E$, $k_{\mathrm{peak}}\eta = 0.126$) to $+0.2\%$ ($\mathrm{De}=1$, $k^{7/3}E$), then rebounds to $+59.4\%$ ($\mathrm{De}=3$) and $+98.0\%$ ($\mathrm{De}=9$) at a $2.3\times$ higher wavenumber $k_{\mathrm{peak}}\eta \approx 0.29\text{--}0.30$.
  2. Contrary to the naive hypothesis that polymers weaken at $\mathrm{De}=3, 9$, $\varepsilon_p/\varepsilon_t$ stays flat at $0.75$ and $-\Pi_f'(r/L=0.01)/\varepsilon_t$ drops monotonically $0.896 \to 0.125 \to 0.052 \to 0.045$.
  3. The real-space polymer flux $-\Pi_p'(r)$ reaches an interior maximum above $\varepsilon_p$ at $r_{\mathrm{rev}}/L = 0.00586, 0.00977, 0.01172$ and then drops for $r < r_{\mathrm{rev}}$ by $\Delta\mathcal{P}_{\mathrm{back}}/\varepsilon_t = 0.0198, 0.0707, 0.0915$ ($3.57\times$ and $4.62\times$ surges in high-$k$ polymer-to-fluid elastic re-injection, supplying $64\%$–$74\%$ of small-scale fluid dissipation).

## 2. Analytical Derivation Milestones
- Derived **Theorem 1**: in the scale-invariant extraction range ($E_f \sim \gamma^{2/3}k^{-7/3}$, $\Pi_f \sim \gamma k^{-1}$), $T_{fp}(k) = -c_\Pi\gamma k^{-2}$ produces a sub-Laplacian spectral sink $\gamma_p(k) \propto \gamma^{1/3}k^{+1/3}$ with effective hyperviscous order $\alpha_{\mathrm{eff}} = 1/6 \ll 1$, exactly matching $\omega_{\mathrm{NL}}(k) \propto k^{1/3}$.
- Derived **Theorem 2**: advective elastic cascade $E_p(k) \sim \varepsilon_p\gamma^{-1/3}k^{-4/3}$ implies $E_p(k)/E_f(k) \propto k^{+1}$; throttling internal relaxation $D_p(k) = (2/\tau_p)E_p(k) \propto \mathrm{De}^{-1}$ forces stored elastic energy $\mathcal{E}_p \propto \mathrm{De}$ to pile up, pushes $k_{\mathrm{rev}}(\mathrm{De})$ downward, and surges high-$k$ $T_{fp}(k) > 0$.
- Derived **Lemma 3.1**: noticed during initial 3D DNS diagnostics that Gaussianized high-$k$ solenoidal modes had shell-averaged Cartesian kurtosis $\approx 3.65$ even while transverse energy-norm flatness approached $1.52$; proved the exact Leray-projector sphere average $K_{\mathrm{Cart,Gibbs}} = 3\langle(1-\hat{k}_x^2)^2\rangle / \langle 1-\hat{k}_x^2\rangle^2 = 18/5 = 3.6000$ alongside $\mathcal{F}_{\mathrm{Gibbs}} = 3/2 = 1.5000$.
- Formulated **Theorem 3**: established the asymmetric local-equipartition verdict (YES for $\mathrm{De}=0\to 1$; NO for $\mathrm{De}=1\to 3, 9$) and identified the mode-flatness degeneracy under random-phase high-$k$ elastic forcing.

## 3. Numerical Closure and 3D DNS Engineering
- **EDQNM Closures (`src/viscoelastic_edqnm.cpp`, `src/edqnm_coupled_2field.cpp`):** Rewrote both closures in C++17 with damped Kraichnan–Frisch Picard iteration to achieve exact discrete conservation ($< 10^{-15}$) and stationary residual $< 10^{-8}$ directly at $Re_\lambda = 460$. Verified the Frisch et al. (2008) hyperviscous benchmark ($\alpha = 0.5\text{--}8$), budget-matched $\mathrm{De} = 1, 3, 9$ runs, sink-only causal ablations, and the zero-prescribed-backscatter coupled 2-field Oldroyd-B closure.
- **3D Pseudospectral DNS (`src/viscoelastic_dns3d.cpp`):**
  - Abandoned initial square-root conformation $\mathbf{B}$ formulation after spectral Gibbs ringing caused $\det\mathbf{B}$ zero crossings.
  - Switched to exact **Fattal–Kupferman (2004) matrix-logarithm** $\boldsymbol{\Psi} = \ln\mathbf{C}$ with **exact analytical exponential eigenvalue relaxation** $c_i^{\mathrm{new}} = e^{-\mathcal{P}\Delta t/\tau_p} c_i + (1 - e^{-\mathcal{P}\Delta t/\tau_p})/\mathcal{P}$, completely eliminating relaxation stiffness blow-up and maintaining strict $\lambda_{\min}(\mathbf{C}) > 0$ globally across $\mathrm{De} \in [0.22, 8.59]$.
  - Implemented SoA paired real-field FFT (`FFT_err = 1.33e-15`, `Parseval_rel = 1.82e-14`) and integrating-factor AB2 stepping.
  - Replaced initial under-resolved $\nu_s = 0.008$ ($k_{\max}\eta = 0.56$) tests with a complete 15-case well-resolved $64^3$ production & causal-surgery suite ($\nu_s = 0.018$, $k_{\max}\eta = 1.02\text{--}1.19$), verifying spontaneous $T_{fp}(k)$ sign reversal at $k_{\mathrm{rev}} = 9\text{--}10$, $E_p/E_f$ crossover, mode statistics against hyperviscous $\alpha = 0.5\text{--}4$ controls, and bump collapse under $T_{fp} \le 0$ causal surgery.
  - Verified FENE-P finite-extensibility robustness (`Lmax = 60`) in the self-contained 9-case live 3D DNS suite inside `verify_all.py`.

## 4. Final Verification
- Executed the full 4-module `verify_all.py` suite end-to-end and recorded exact stdout in `verification_output.txt`.
- Exported the full redacted session trajectory directly from the live session transcript and verified zero leaks, SHA-256 checksums, and repository CI checks.
