# Research & Verification Log — PC-009575

## 1. Literature Verification & Source Extraction

- Opened and extracted exact observational measurements, selection functions, and theoretical formulations directly from 18 primary sources:
  - Problem statement & Szekeres theory: Célérier (`2609.01154`, `2604.16160`, `2407.04452`), Hellaby & Krasiński (`gr-qc/0206052`), Nwankwo–Ishak–Thompson (`1005.2989`), Bolejko–Nazer–Wiltshire (`1512.07364`). Confirmed during verification that `1512.02216` is an unrelated Pierre Auger AERA paper and excluded it.
  - Cosmic dipole data & reviews: Secrest et al. (`2505.23526`, `2206.05624`), Cai–Ding–Wang (`2211.06857`), Böhme et al. (`2509.16732`), Bashir et al. (`2511.00822`), Land-Strykowski et al. (`2607.25703`), Oayda et al. (`2610.35207`, including visual inspection of `figx-corner.pdf` for exact RACS-low3/mid1 SBI posteriors), Bertacca et al. (`2610.17022`), Nusser & Tiwari (`1505.06817`).
  - CMB, BAO, & SNe Ia baselines: Planck 2018 V/VI/VII (`1907.12875`, `1807.06209`, `1906.02552`) plus official ESA PLA `COM_PowerSpect_CMB-TT-full_R3.01.txt` for exact $D_2 = 225.895\,\mu\mathrm{K}^2$ and $D_3 = 936.920\,\mu\mathrm{K}^2$; Pantheon+ (`2202.04077`).
- Spotted an analytical discrepancy during review of Célérier (`2609.01154`, eqs. 33–34): exact differentiation of $E(r,p,q)$ proves $E'/E = -\mathcal{A}(r)\cos\gamma$ is strictly pure $\ell = 1$ with identically zero monopole $A_0 = 0$ (verified numerically to $1.56\times 10^{-17}$).

## 2. Exact 4D Ray-Tracer Development & Numerical Diagnostics

- Constructed a general 3D quasi-spherical $\Lambda$-Szekeres ray-tracing engine in C++17 + OpenMP with dual stereographic charts `(p, q) <-> (p, q)/(p^2+q^2)`, exact 4D null geodesics, parallel-transported Sachs screen basis $\{e_1^\mu, e_2^\mu\}$, and Jacobi optical-scalar matrix $\ddot{\mathcal{D}}_{AB} = \mathcal{R}_{AC}\mathcal{D}_{CB}$ including both Ricci focusing and Petrov-D electric Weyl shear $\Psi_2$.
- **Diagnostic fixes applied and verified during development:**
  1. *Origin ($r \to 0$) geometric step control & pericenter angular step control:* Initial fixed-$\Delta t$ steps starting near $r_0 = 10^{-6}$ and pericenter passages of off-center rays ($r_{\mathrm{obs}} > 0$) degraded screen orthonormality. Adding combined radial ($\Delta t \propto r/|k^r|$) and pericenter angular ($\Delta t \propto 1/\omega_\perp$) step caps reduced null and screen-orthonormality errors to $2\times 10^{-7}\text{--}2\times 10^{-6}$.
  2. *Exact endpoint quadrature in comoving distance:* Switching $\chi(z)$ from linear integration in $a$ to $a = u^2$ improved unboosted $d_A(z_*)/d_{A,\mathrm{bg}}$ accuracy from $2.4\times 10^{-3}$ to $3.57\times 10^{-7}$.
  3. *Post-step crossing detection at $t = t_{\mathrm{ls}}$:* Because $|k^t| \propto t^{-2/3}$ accelerates rapidly near last scattering, checking post-step `sn.y[0] <= t_stop` with 4-iteration Newton refinement ensured every ray (including inward antipodal kSZ rays crossing the origin) hit $t = t_{\mathrm{ls}}$ cleanly.
  4. *Exact sub-step redshift-bin interpolation:* Replacing discrete step binning with exact linear-segment overlap integration at bin boundaries `Z_TOMO` eliminated $\mathcal{O}(\Delta t)$ aliasing in tomographic bins and reproduced exact $\Lambda$CDM Ellis–Baldwin invariance across all 5 cosmic-time bins to $2.0\times 10^{-6}$.
- **Independent cross-checks passed (`CHECK 1`–`CHECK 3`):**
  - Exact $\Lambda$CDM kinematic boost ($\beta = 1.23357\times 10^{-3}$): CMB dipole error $4.06\times 10^{-7}$, CMB aberration error $4.06\times 10^{-7}$, all four surveys matching exact Ellis–Baldwin to $\le 2.0\times 10^{-6}$.
  - Exact 3D FLRW gauge invariance ($\kappa = 0, t_B = 0, S', P', Q' \neq 0, r_{\mathrm{obs}} = 0.25$): $\max|\Delta z/z| = 3.81\times 10^{-8}$, $\max|\Delta d_A/d_A| = 2.09\times 10^{-8}$, number-count anisotropy $1.98\times 10^{-7}$.
  - Exact 4D finite-difference Riemann tensor contraction vs. analytic Ricci + Petrov-D $\Psi_2$ optical tidal matrix in 3D non-axisymmetric $\Lambda$-Szekeres: relative errors $1.48\times 10^{-9}$, $6.97\times 10^{-8}$, $7.82\times 10^{-11}$.

## 3. Physical Findings & Multi-Class Exploration

- Audited the spherical LTB void benchmark of Cai, Ding & Wang (`2211.06857`): exact 4D ray tracing with $\delta_V = -0.0500, r_V = 3.4\,\mathrm{Gpc}, \Delta_r = 0.41\,\mathrm{Gpc}, r_{\mathrm{obs}} = 292\,\mathrm{Mpc}, v_{\mathrm{obs}} = 0$ yields $T_{\mathrm{dip}} = 6.40\times 10^{-4}$ (not $1.23\times 10^{-3}$), demonstrating that their eq. (14) double-counted $v_H/c$.
- Discovered the **CMB-aberration sign obstruction** in uncompensated single-scale voids/overdensities (Class 1 LTB and Class 2 minimal 1-scale centered Szekeres), where lensing convergence pulls $v_{\mathrm{aberr}}$ down to $62\text{--}77\,\mathrm{km\,s^{-1}}$ ($> 2.2\sigma$ tension with Planck).
- Discovered the **decaying-mode kSZ catastrophe** via exact nonlinear ray-traced kSZ: $|t_B(0)| = 4.8\times 10^{-5}\,H_0^{-1} \approx 0.7\,\mathrm{Myr}$ yields $D_{3000}^{\mathrm{kSZ}} = 7.77\times 10^4\,\mu\mathrm{K}^2$, strictly enforcing $t_B'(r) \approx 0$.
- Identified three globally admissible, compensated multi-scale pure-growing-mode $\Lambda$-Szekeres solutions (**Models S1, S2, S3**) dropping 10-observable $\chi^2$ from $56.39$ ($\Lambda$CDM) to $8.27, 4.68,$ and $1.91$, and verified full 240-ray 3D directional & masked-sky recovery (including non-axisymmetric rotating axes $P',Q'\neq 0$), catalogue systematics, redshift-tomography predictions, and $\Lambda$CDM primordial Gaussian excursion rarity ($10\sigma\text{--}272\sigma$).


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15424#issuecomment-8231363992) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/1273b98d9a83b6db53e7ed1f7504ff8279426eac/problems/cosmology/PC-009575-szekeres-cosmic-dipole). The former amplitude statistic omitted the directional penalty. The previous centre-based kSZ proxy is replaced by propagation from the actual observer, with a homogeneous control, angular refinement and a separate radial grid comparison. All other numerical profile comparisons in the prior version are exploratory only.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
