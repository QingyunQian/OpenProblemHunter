# PC-008277: Vortical and Wave-Mode Energy Exchange in Stably Stratified Thin Layers

Complete analytical and direct numerical resolution of Physics Commons problem **PC-008277** (*Vortical and wave-mode energy exchange in stably stratified thin layers*, posed in Musacchio & Boffetta 2017 following Sozza et al. 2015).

## Key Results

1. **Exact 8-Sector Orthogonal Decomposition & Selection Rules (Theorem 1):**
   Decomposing the triply periodic Boussinesq state into 5 individually solenoidal kinetic sectors (`2DV`, `3DV`, `VSHF`, `2DW_K`, `3DW_K`) and 3 potential sectors (`2DW_P`, `3DW_P`, `B_SH`) yields exact mode-to-mode transfers $T_{A\to B}^{(C)}(k_h)$ and $T_{P\to Q}^{(C)}(k_h)$ with exact pairwise antisymmetry, exact pressure cancellation, zero direct transfer from any vortical/shear mode into barotropic `2DW_K` waves, and the exact steady-state Master Conversion Identity:
   $$
   \mathcal{C} \equiv -\langle u_z b \rangle = \varepsilon_\kappa = \mathcal{T}_{2DV\to 3DW_K}^{(3DW_K)} + \mathcal{T}_{2DV\to 3DW_K}^{(3DV)} + \mathcal{T}_{3DV\to 3DW_K}^{(2DV)} + \mathcal{T}_{3DV\to 3DW_K}^{(R)} + \mathcal{T}_{VSHF\to 3DW_K}^{(R)} - \varepsilon_{W_K,\nu}.
   $$

2. **Toroidal Lie-Bracket Equipartition & `VSHF` Poloidal-Orthogonality Theorem (Theorem 2):**
   For any two horizontal solenoidal fields, $(\mathbf{b}\cdot\nabla)\mathbf{a} - (\mathbf{a}\cdot\nabla)\mathbf{b} = \nabla\times(\Psi\hat{\mathbf{z}})$ is strictly toroidal ($\perp \hat{\mathbf{e}}_2(\mathbf{k})$ at every $\mathbf{k}$), proving **mode-by-mode and shell-by-shell**:
   - $T_{2DV\to 3DW_K}^{(3DV)}(k_h) \equiv T_{3DV\to 3DW_K}^{(2DV)}(k_h)$ for every $k_h$ (verified to $5.83\times 10^{-19}$),
   - $T_{2DV\to 3DW_K}^{(VSHF)}(k_h) \equiv 0$, $T_{3DV\to 3DW_K}^{(VSHF)}(k_h) \equiv 0$, and $T_{PE}^{(VSHF)}(k_h) \equiv 0$ for every $k_h$.

3. **Wave–Eddy Critical-Balance Resonance & Crossover at $Fr \sim S$ (Theorem 3 & 8-Point DNS Scan):**
   Matching the fundamental baroclinic wave frequency $\omega(k_h, k_H)$ to the 2D forcing eddy rate $\tau_f^{-1} = Fr\,N_b$ yields $k_{\mathrm{conv}} \approx (Fr/S)k_f$ and derives Sozza et al.'s $S_c \simeq Fr$ scaling. Across our 8-point exact-Laplacian DNS scan ($Fr = \infty \to 0.087$, $S = 0.25$):
   - Upscale cascade fraction $\varepsilon_\alpha/\varepsilon_{\mathrm{inj}}$ drops $5.2\times$ ($0.376 \to 0.072$) as conversion $\mathcal{C}/\varepsilon_{\mathrm{inj}}$ rises to $0.251$ ($Fr=0.173$).
   - **`2DV`-involving transfers supply $\sim 99\%$ of all wave feeding**, crossing over right at $Fr \sim S$ from direct `3DW_K`-advected self-extraction ($56\%\text{--}66\%$ for $Fr \gtrsim S$) to the exact symmetric `2DV`–`3DV`–`3DW_K` triad pair $2\,\mathcal{T}_{2DV\to 3DW_K}^{(3DV)}$ (**$56\% \to 81\%$** for $Fr < S$).
   - Conversion migrates from $k_h \sim k_H$ ($k_{\mathrm{cent}} = 13.11$ at $Fr=1.04$) straight to the forcing band ($k_{\mathrm{peak}} = 4$, $k_{\mathrm{cent}} \to 3.10 \approx k_f$, $k_z = k_H$ carrying $\sim 100\%$ of $\mathcal{C}$), while **`2DV` horizontal straining $T_{PE}^{(2DV)}(k_h)$ carries $77\%\text{--}100\%$ of the peak forward horizontal PE flux** evacuating converted PE to diffusive scales.

4. **Controlled Causal Surgery & Robustness:**
   - Removing `3DV` (`no3dv`) collapses conversion $6.1\times$ ($0.189 \to 0.031$) and restores the 2D upscale cascade ($\varepsilon_\alpha/\varepsilon_{\mathrm{inj}} = 0.969$).
   - Zeroing only $(\mathbf{u}_{2D}\cdot\nabla_h)b$ (`no_2dv_adv_b`) reduces conversion by $18\%$ ($0.189 \to 0.155$) and restores $+25\%$ of upscale flux.
   - Confirmed across vertical doubling (`64x64x32`), horizontal grid doubling (`128x128x16`), `RK4` integration, higher-$Re_H$ biharmonic dissipation ($p=2$), thinner aspect ratio ($S = 0.1875$), and unfrictionalized free-growth ($\alpha = 0$).

## Files

- `proof.md`: Complete analytical derivations (Theorems 1–3), DNS methodology, full stratification & scale-by-scale tables, causal surgery analysis, and verified bibliography.
- `boussinesq_dns.cpp`: Zero-dependency C++17 3D triply-periodic Boussinesq pseudospectral DNS solver and exact 8-sector triad analyzer (`IFRK2`/`IFRK4`, $2/3$-rule dealiasing, built-in `--unit_test` and ablation modes).
- `verify_all.py`: Self-contained Python 3 + `g++` verification suite compiling `boussinesq_dns.cpp`, running machine-precision theorem checks (`< 1e-13`), executing a live 3-case parallel 3D DNS replay (`Nb=0`, `Nb=12`, `no3dv(Nb=12)`), and auditing all archived datasets in `data/`.
- `verification_output.txt`: Exact verification log from executing `python3 verify_all.py`.
- `data/`: Archived JSON summaries and scale-by-scale `kh`/`kz` CSV spectra from the full DNS campaign.
- `log.md`: Detailed research and computational log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted AI session trajectory.
- `SHA256SUMS`: SHA-256 integrity manifest.

## Reproduction

```bash
python3 verify_all.py
```

Requires only Python 3 (standard library) and a C++17 compiler (`g++` or `c++`). Completes in ~1.5–2 minutes.
