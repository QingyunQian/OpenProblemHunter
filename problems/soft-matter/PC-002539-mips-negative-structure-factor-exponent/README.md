# PC-002539: Origin of the Negative Effective Structure-Factor Exponent Near 3D MIPS

- **Problem ID:** `PC-002539` (`PC-2539`)
- **Domain:** Soft Matter / Active Matter / Statistical Physics
- **Status:** Solved & Verified (Analytical Proofs + Equilibrium 3D Conserved Ising Controls + 12-Run 3D Athermal WCA ABP Simulations & Transient-Interface Removal Audit)

## Summary of Result

In the 3D athermal WCA active Brownian sphere simulations of Feng, Evans, and Omar (*Phys. Rev. E* **111**, 045403, 2025; `arXiv:2502.09069`) at $\phi = 0.48$ in an elongated $1{:}1{:}4$ periodic box ($N = 128{,}000$), low-$k$ fits of $S(k) \sim k^{-2+\eta_{\mathrm{eff}}}$ yield $\eta_{\mathrm{eff}} < 0$ starting at $\ell_0/\sigma \approx 17.5$ (below $\ell_c/\sigma = 18.850(48)$) while Ornstein–Zernike fits diverge to $\xi \gg L_x$ even though sub-box scaling follows 3D Ising universality.

**Direct answer to the open question:** **No — transient interfaces separating dense and dilute patches do *not* account for the negative $\eta_{\mathrm{eff}}$ near and below $\ell_c$, and removing transient dense–dilute patches does *not* eliminate $\eta_{\mathrm{eff}} < 0$.** Instead, the anomaly decomposes quantitatively into four distinct effects:

1. **Primary physical cause below and near $\ell_c$ ($\ell_0/\sigma \in [17.5, 19.5]$) — Non-local active persistence-length ($k\ell_0 \gtrsim 1$) kinetic dispersion:** Every wavenumber in the `q[:10]` fit window satisfies $k\ell_0 \in [3.2, 6.3] \gg 1$. Solving the exact all-harmonics ($l = 0, 1, 2, \dots$) linearized fluctuating Smoluchowski–Dean equation of a strictly homogeneous, interface-free 3D athermal ABP fluid proves $1/S^{(\infty)}(k) = A_0 + A_2 k^2 + A_4^{(\infty)} k^4 + O(k^6)$ with strictly positive $A_4^{(\infty)} = D_c(140 D_R D_c - v_0^2)/(2100 D_R^3) = A_2 \ell_{\mathrm{kin}}^2 > 0$ at criticality ($\ell_{\mathrm{kin}} \approx 4.2\,\sigma$). This drives $\eta_{\mathrm{eff}}(k) < 0$ for all $k > k_* = (\xi\ell_{\mathrm{kin}})^{-1/2}$ even in a 100% homogeneous fluid, fits all 336 published data points ($\ell_0/\sigma \in [16.0, 19.0]$, 48 bins) to **0.65% log-RMSE** with linear spinodal extrapolation $\ell_c/\sigma = 18.92$, and is independently confirmed by cubic $N = 32{,}000$ 3D ABP runs ($\eta_{\mathrm{eff}} = -0.569 \pm 0.066$ at $\ell_0/\sigma = 18.5$ with zero slabs) and equilibrium 3D conserved Ising $1{:}1{:}4$ controls ($\ell_{\mathrm{kin}} = 0 \implies \eta_{\mathrm{eff}} > 0$ strictly at $T = T_c$).
2. **Onset fitting artifact at $\ell_0/\sigma = 17.5$ — Left-edge reciprocal-lattice binning bias ($\Delta\eta_{\mathrm{bin}} \approx -0.05$):** Regressing $\ln S_b$ against left bin edges $q_b$ instead of exact shell averages $\langle k\rangle_b$ injects $\Delta\eta_{\mathrm{bin}} = -0.0490$ on $k^{-2}$ and flips pure 3D Ising $k^{-2+0.0363}$ to $-0.0118$. Fixing $q_b \to \langle k\rangle_b$ removes **56%** of the published $\ell_0/\sigma = 17.5$ anomaly ($-0.103 \to -0.045$) and eliminates the OZ explosion at $\ell_0/\sigma = 17.5$ ($\xi_{\mathrm{OZ}}: 6870\,\sigma \to 26.97\,\sigma < L_x$).
3. **Secondary physical effect near $\ell_c$ — Transient dense–dilute patches (~20–55% of excess slope):** Frame-level removal of the top 50% and top 75% of transient-patch configurations (by $\sigma_\phi$ or $f_{\mathrm{dense}} + f_{\mathrm{dilute}}$) across 12 live 3D WCA ABP runs shifts $\eta_{\mathrm{eff}}$ upward by $+0.10\text{ to }+0.30$ near $\ell_c$, yet even the purest bottom-25% homogeneous frames remain decisively negative ($-0.499 \pm 0.103$ in cubic $32\mathrm{k}$ at $\ell_0/\sigma = 18.5$; $-0.281 \pm 0.044$ already in homogeneous $\ell_0/\sigma = 16.0$).
4. **Dominant interfacial effect above $\ell_c$ ($\ell_0/\sigma \ge 20.5$) — Asymmetric $1{:}1{:}4$ diffuse-slab pure-$z$ harmonics:** Off-lattice liquid–gas asymmetry ($f_{\mathrm{liq}} \approx 0.395 \neq 0.5$) switches on even and odd pure-$z$ slab harmonics $n_z = 4, 5, 6, 7, 8$ exclusively in bins $b \in \{0, 2, 4, 7, 9\}$. With zero free amplitude ($\Delta\rho = m/v_D$ fixed by measured $m = 0.218$), the exact diffuse-slab formula reproduces the $\ell_0/\sigma = 22.0$ sawtooth (including the $n_z = 5$ node) and is directly replicated in asymmetric ($\phi = 0.44$) equilibrium 3D conserved Ising controls below $T_c$.

Sub-box susceptibility recovers 3D Ising scaling because **78.2%** of its spectral weight at $\ell_0/\sigma = 18.5$ sits in IR modes $k < 2\pi/L_x$ excluded from the $S(k)$ fit, where $k\ell_{\mathrm{kin}} \ll 1$.

## Files

- `proof.md` — Complete mathematical proofs (Theorems 1–4), forensic analysis of published $N = 128{,}000$ data, equilibrium 3D conserved Ising controls, and 12-run 3D WCA ABP transient-interface removal results.
- `verify_all.py` — Self-contained Python + compiled C++17 verification suite checking all 5 analytical, forensic, Ising-control, and 3D ABP trajectory modules end-to-end.
- `verification_output.txt` — Recorded verification output from running `python3 verify_all.py`.
- `data/` — Raw per-frame (`*_frames.csv`) and shell-averaged (`*_spectra.csv`) datasets for all 12 production 3D athermal WCA ABP runs ($N = 16{,}000$ and $32{,}000$, $1{:}1{:}4$ and $1{:}1{:}1$).
- `log.md` — Research log documenting derivations, simulation benchmarks, bug checks, and dead ends.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported directly from the solver transcript.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## How to Verify

```bash
python3 verify_all.py
```

Requires Python 3 with `numpy` and `scipy` plus a C++17 compiler (`g++` or `clang++`).
