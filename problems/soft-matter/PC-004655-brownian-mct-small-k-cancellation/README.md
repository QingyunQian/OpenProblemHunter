# PC-004655: Long-Wavelength Brownian Memory-Kernel Cancellation and Stokes–Einstein Decoupling

Complete analytical and numerical solution to Physics Commons problem **PC-004655** (posed in Appendix A of Pihlajamaa, Debets, Laudicina, and Janssen, *SciPost Phys.* **15**, 217 (2023), `arXiv:2307.03443`).

## Main Results

1. **Exact Smoluchowski Cancellation Theorems (`proof.md`, Section 2).**
   - In any ergodic overdamped Brownian liquid (one-component or binary mixture with equal bare diffusivity $D_0$), the exact Volterra kernel $W(k,t)$ obeys the universal zero-frequency sum rule $\tilde{\mathbf{W}}(k) \equiv \int_0^\infty \mathbf{W}(k,t)\,dt = \mathbf{0}$ for all $k>0$, so $\tilde{\mathbf{K}}(k) = \tilde{\mathbf{K}}_{\Omega^\dagger}(k) = \mathbf{I}_1 + \mathbf{I}_2 + \mathbf{I}_3$ cancels from $O(k^0)$ to $O(k^2)$ purely among the three terms of $\tilde{\mathbf{K}}_{\Omega^\dagger}$.
   - In an asymmetric binary mixture ($S_{nc}(0)\ne 0$), naive scalar total-density projection **fails** to vanish as $O(k^2)$ and saturates at a supercooling-divergent interdiffusion plateau $\tilde{K}_{\mathrm{tot}}(0) = (S_{nc}(0)/S_{nn}(0))^2(1+\tilde{K}_{cc}(0))$. The exact $2\times 2$ orthonormalized Bhatia–Thornton $(n,c)$ matrix projection restores $\tilde{K}_{nn}(k) = (\eta_\parallel^{\mathrm{int}}/(\rho\zeta))k^2 + O(k^4)$ via a **double $1-2+1=0$ cancellation** of both static compressibility and supercooling-divergent interdiffusion $\pm S_{nc}^2 \tilde{K}_{cc}(0)$, yielding the deeply-supercooled cancellation law governed by the collective viscosity–interdiffusion SE product $r(T) \equiv (\tilde{K}_{nn}/k^2)/\tilde{K}_{cc}(0) = \eta_\parallel^{\mathrm{int}} M_{cc}/(\rho k_B T)$:
     $$\mathcal{C}_{nn}(k,T) \longrightarrow \frac{r(T)\,k^2}{4 S_{nc}(0)^2 + (1-2S_{nn}(0))^2 r(T)\,k^2}.$$
   - Direct numerical Volterra inversion of Eq. (A6) develops a condition number $\kappa_{\mathrm{Volterra}} = 1 + \tilde{K}$ at deep supercooling; we resolve this with an exact derivative-free, force-free Integrated-GLE + completely-monotone PSD spectral inverter achieving $0.04\%$–$0.7\%$ exact forward-GLE error.

2. **Exact BD vs Standard Brownian MCT (`proof.md`, Sections 3–5).**
   - **System 1 (Monodisperse 3D WCA, $\rho=0.95$, $N=2000$, $k_{\min}=0.490$, $T=3.0, 2.0, 1.0$)**: Direct raw-integral verification of $I_1, I_2, I_3$, $\tilde{W}\approx 0$, $\tilde{K}_{\mathrm{vol}}\approx \tilde{K}_{\mathrm{GLE}}$, and $\tilde{K}/k^2 \approx 0.6 \to 0.90 \to 2.30$ (vs scMCT $0.95 \to 1.74 \to 8.03$).
   - **System 2 (50:50 Binary Harmonic Spheres, $\rho=0.675$, $N=2000$ at 7 temperatures $T\times 10^4 = 40.0 \to 6.4$ + $N=4000$ finite-size checks down to $k_{\min}=0.347$)**: $\tau_A$ grows $521\times$, $D_A\tau_A$ rises $+89\%$ above its high-$T$ minimum ($0.01656 \to 0.03127$), and $r_{\mathrm{BD}}(T)$ surges $\sim 6\times$ ($0.19 \to 1.2\text{–}1.4$), weakening small-$k$ cancellation ($\mathcal{C}_{nn}^{\mathrm{BD}}(k_{\min}) = 0.008 \to 0.282$, $\mathcal{C}_{nn}^{\mathrm{BD}}(0.875) = 0.163 \to 0.727$).
   - **Standard $2\times 2$ scMCT** ($T_c^{\mathrm{MCT}} = 17.45\times 10^{-4}$, 6 decades $\tau_A = 33.2 \to 3.06\times 10^7$) preserves exact $O(k^2)$ scaling automatically, but locks $r_{\mathrm{scMCT}} \to 0.55965$, $\mathcal{C}_{nn}(0.125) \to 0.019830$, $\mathcal{C}_{nn}(0.375) \to 0.142830$, and $D_A\tau_A \to 0.01032$.
   - **Direct-MCT[BD]** matches $\tilde{K}_{nn}/k^2$ to within $\sim 15\text{–}20\%$ across all 7 temperatures ($2.41 \to 411$ vs BD $1.1 \to 450\text{–}530$), yet overestimates $\tilde{K}_{cc}(0)$ by $3.2\times$ ($1182$ vs BD $369$).

3. **Decisive Answer on Stokes–Einstein Decoupling (`proof.md`, Section 6).**
   - **No**: small-$k$ collective kernel errors do **not** cause MCT's failure to predict SE decoupling.
   - Deep small-$k$ modes ($q \le 1.5$) carry only **$0.32\%$–$0.96\%$** of $D_A^{-1}$ across all BD/MCT datasets; completely zeroing $q \le 1.5$ ($q \le 2.5$) increases $D_A\tau_A$ by at most **$+0.97\%$** ($+7.63\%$) versus the **$+187\%$ ($2.87\times$)** BD-vs-scMCT gap.
   - Supplying **100% exact BD $\mathbf{F}_{\mathrm{BD}}(q,t)$ and $F_\alpha^{s,\mathrm{BD}}(q,t)$ at all $q$** into the standard MCT self-diffusion kernel still underestimates $D_A$ by **$4.38\times$** at $T=6.4\times 10^{-4}$ and predicts $D_A\tau_A$ **falling** ($-45\%$) while BD **rises** ($+89\%$). Both SE violation and the small-$k$ cancellation mismatch stem from the same cage-scale ($q \sim k_*$) dynamic-heterogeneity breakdown of MCT's factorization closure in diffusive channels ($\tilde{M}_\alpha^s$ and $\tilde{K}_{cc}$).

## Repository Contents

- `proof.md` — Complete analytical proofs, numerical tables, and causal counterfactual analysis.
- `verify_all.py` — Self-contained Python 3 verification suite (all 7 modules: analytical $2\times 2$ identities, synthetic Volterra/Integrated-GLE inverter tests, Percus–Yevick & small-$k$ Gauss–Legendre MCT validation, System 1 WCA replay, System 2 binary harmonic BD replay, 6-decade scMCT replay, and 4-way Stokes–Einstein counterfactual).
- `verification_output.txt` — Full recorded output of `python3 verify_all.py`.
- `log.md` — Chronological derivation, simulation, and debugging log.
- `src/` — Compiled C++17+OpenMP simulation and MCT solvers (`sim_mono_wca.cpp`, `sim_harm_2x2.cpp`, `mct_2x2.cpp`).
- `data/` — Static structure factors (`*.sk`), 6-decade & WCA MCT outputs (`*_mct_k.dat`), and BD summary JSON datasets (`mono_wca_summary.json`, `binary_harmonic_summary.json`).
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest for all tracked files.

## Quick Verification

```bash
python3 verify_all.py
```

Optional C++17+OpenMP compilation check (requires `g++` or `clang++`):

```bash
python3 verify_all.py --compile-check
```
