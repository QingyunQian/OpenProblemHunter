# PC-005295: Structural Order Beyond $(\phi, \langle Z \rangle)$ and Hyperstaticity–Stability Relationship in High-Dispersity Ultrastable Sphere Packings

Complete analytical derivation and multi-ensemble numerical verification for Physics Commons open problem **PC-005295** (`PC-5295`, posed in R. S. Hoy, *Phys. Rev. E* **112**, 045417 (2025), `https://arxiv.org/abs/2506.16521`).

## Main Results

1. **Pair-Correlation Smearing & Small-Sphere Volume-Weight Collapse (`proof.md`, Theorem 1).**
   - For $P_{\mathcal{R}}(\sigma) \propto \sigma^{-3}$ across $\Delta \in [0.25, 0.50]$ ($\mathcal{R} = \sigma_{\max}/\sigma_{\min} \in [2.3904, 5.9064]$), proves that the pair-contact distance width $\mathrm{CV}(\sigma_{ij}) = \Delta/\sqrt{2} \in [0.177, 0.354]$ smears out radial shells in $g(r)$ and $S(q)$ (leave-one-out classification AUC collapses to $0.52\text{--}0.64$ for $\Delta \ge 0.35$), while the solid-volume share of the smallest $50\%$ of spheres collapses as $F_V(\frac{1}{2};\mathcal{R}) = (\sqrt{2/(1+\mathcal{R}^{-2})}-1)/(\mathcal{R}-1)$, falling from $21.91\%$ ($\Delta=0.25$) to $8.04\%$ ($\Delta=0.50$).

2. **Exact Parameter-Free Geometric Order Statistics Strictly Beyond $(\phi, \langle Z \rangle)$ (`proof.md`, Theorem 2).**
   - Using the exact 3D Radical-Voronoi (Laguerre) tessellation (partition error $\le 1.22\times 10^{-15}$ across all 108 packings), proves the exact algebraic identity $\Psi_{\mathrm{het}} \equiv \phi\langle 1/\phi_i^{\mathrm{rad}}\rangle_N - 1 = -(\phi/\langle\sigma^3\rangle_N)\mathrm{Cov}_N(\sigma_i^3, 1/\phi_i^{\mathrm{rad}})$ (residual $\le 1.92\times 10^{-15}$).
   - Identifies two complementary, cutoff-free Radical-Voronoi order statistics that separate augmented `LS+SWAP+TDOF` packings ($Z \approx 6.5\text{--}6.7$) from plain `LS`, **matched-$\phi$** overcompressed `LS` (`LS-match-phi`), and **matched-$\langle Z \rangle$** overcompressed `LS` (`LS-match-Z`):
     - **Radical-Voronoi cell isoperimetric sphericity** $\Psi_{\mathrm{iso}} = \langle 36\pi(V_i^{\mathrm{rad}})^2/(A_i^{\mathrm{rad}})^3\rangle_N$ is strictly invariant under isotropic overcompression of plain `LS` ($|\Delta\Psi_{\mathrm{iso}}| \le 0.0013$ across `LS`, `LS-match-phi`, `LS-match-Z`), yet separates `LS+SWAP+TDOF` with **AUC $= 1.000$** ($|d| = 5.8\text{--}17.5$) across all $\Delta \in [0.25, 0.50]$ and retains **$1 - R^2 = 0.14\text{--}0.98$, residual AUC $= 0.990\text{--}1.000$** in linear partial-OLS controlling for $(\phi, \langle Z \rangle)$.
     - **Multi-scale Apollonian cage closure**—quantified by the exact Morse–Corwin inscribed-sphere log-clearance $\Psi_{\mathrm{ins}} = \langle \ln(R_i^{\mathrm{ins}}/R_i)\rangle_N$, $\Psi_{\mathrm{het}}$, and $\Psi_\eta = \mathrm{Std}(\eta_i)$—achieves **AUC $= 1.000$** across all 16 pairwise contrasts (`LS`, `LS-match-phi`, `LS-match-Z`, and `LS+SWAP` vs. `LS+SWAP+TDOF`) for $\Psi_{\mathrm{ins}}$, with $\Psi_{\mathrm{het}}$ and $\Psi_\eta$ reaching partial-OLS residual **AUC $= 1.000$** at high dispersity ($\Delta = 0.45, 0.50$).

3. **Coordination-Distribution & Nonaffine Decomposition of Bulk and Shear Moduli (`proof.md`, Theorem 3).**
   - Under identical Hertzian and Harmonic repulsive contact laws, verifies exact prestress-inclusive affine–nonaffine elastic moduli $K = K_{\mathrm{aff}} - K_{\mathrm{na}}$ and $G = G_{\mathrm{aff}} - G_{\mathrm{na}}$ against finite-difference AQS slopes to $\le 8.6\times 10^{-7}$, and proves an exact four-factor log-decomposition separating density $\rho$, active contacts $Z_{\mathrm{act}}$, coordination-size Born weight $\bar{w}_M$, and nonaffine suppression $(1 - \chi_M)$.
   - For the bulk modulus $K$, newly jammed small–small and large–small interstitial contacts dilute per-contact Born stiffness ($\Delta\ln\bar{w}_K$ becomes strongly negative at $\Delta = 0.45\text{--}0.50$), while density and nonaffine bulk suppression ($\chi_K$ cut by $35\%\text{--}44\%$) yield a net $1.18\times\text{--}1.53\times$ boost at $\Delta\phi = 10^{-3}$.
   - For the shear modulus $G$, plain `LS` and `LS+SWAP` (without TDOF) jam isostatically with $\chi_G \approx 0.95\text{--}0.98$, whereas frozen hyperstatic excess $\Delta Z_{\mathrm{bb}} \approx 0.56\text{--}0.74$ and $3.3\times\text{--}4.6\times$ more states of self-stress in `LS+SWAP+TDOF` slash $\chi_G$ to $0.77\text{--}0.80$, amplifying $G$ by **$5.3\times\text{--}13.0\times$** (Hertzian) and **$4.5\times\text{--}8.8\times$** (Harmonic) at $\Delta\phi = 10^{-3}$—and maintaining strictly higher $G/K$ and lower $\chi_G$ even against overcompressed `LS-match-Z`!
   - The $<9\%$ large-contact tail ($Z_i > 12$) carries over **$51\%$** of all affine bulk and shear Born stiffness at $\Delta = 0.50$.

4. **Nonaffine Stratification, Self-Stress Buffering, and Shear–Compression Nonlinear Asymmetry (`proof.md`, Theorem 4).**
   - Particle-level nonaffine velocity anti-correlates consistently with coordination ($\mathrm{Corr}(\ln v_{\mathrm{na},i}^2, Z_i) \approx -0.28\text{ to }-0.32$) and size: low-$Z$ small spheres dominate nonaffine motion while large-$Z$ hubs move nearly affinely.
   - Under AQS simple shear, hyperstatic `LS+SWAP+TDOF` suppresses nonaffine motion, buffers $34\text{--}48$ broken contacts before $10\%$ departure from linearity ($\gamma_{\mathrm{nl},10} = 1.17\text{--}1.87\times 10^{-3}$ vs. $1.0\times 10^{-5}\text{--}5.4\times 10^{-4}$ in `LS`), raises shear yield stress $\sigma_y$ by **$21\times\text{--}107\times$** (Hertzian) and **$12\times\text{--}40\times$** (Harmonic), and delays catastrophic yielding beyond $\gamma = 3\times 10^{-2}$ (vs. $\gamma_y \approx 1.5\text{--}4.3\times 10^{-3}$ in `LS`).
   - Under AQS isotropic compression, affine contact closing produces opposite-sign stiffening: Hertzian `LS+SWAP+TDOF` follows the exact affine Hertzian law $\mathcal{D}_{\mathrm{comp}} \approx +\frac{1}{4}\phi_0\varepsilon_V/\Delta\phi_0$ with $3\times\text{--}4\times$ smaller nonaffine motion, while Harmonic compression isolates large nonaffine buckling softening in plain `LS` vs. smooth linear elasticity up to $\varepsilon_{\mathrm{nl},10} \approx 7\text{--}10\times 10^{-3}$ in `LS+SWAP+TDOF`.

## Repository Contents

- `proof.md` — Complete analytical proofs (Theorems 1–4), quantitative verification tables across all 6 suites, scope/limitations, and verified references.
- `verify_all.py` — Self-contained Python 3 (stdlib only) + embedded C++17/OpenMP verification engine (6 suites, 108 packings across $N = 256, 512$, 64 $\Delta\phi$-scaling points, 8 matched-pressure points).
- `verification_output.txt` — Verbatim recorded output of `python3 verify_all.py` (`"all_passed": true`).
- `log.md` — Chronological research, calibration, debugging, and verification log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported from the live session transcript.
- `SHA256SUMS` — SHA-256 checksums for all tracked files.

## Quick Verification

Requires Python 3.9+ (standard library only) and `g++` (C++17, OpenMP optional):

```bash
python3 verify_all.py --workers 8
```

## Contributor & License

- **Contributor:** `Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver`
- **License:** Text and data under CC BY 4.0; code under Apache-2.0.
