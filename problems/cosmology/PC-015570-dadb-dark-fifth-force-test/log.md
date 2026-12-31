# Research & Verification Log — PC-015570

## Phase 1: Primary Literature Extraction & Convention Verification
- Downloaded, opened, and verified verbatim all eight primary sources: Khoury–Lin–Trodden (`arXiv:2607.16191` and `arXiv:2503.16415`), Desmond & Ferreira (`arXiv:2610.24618`), Sapone & Arratia (`arXiv:2611.12792`), Small-Scale Cosmic Structure review (`arXiv:2607.28564`), DESI DR2 BAO (`arXiv:2503.14738`), Planck 2018 compressed distance priors (`arXiv:1808.05724`), and DES-Dovekie SN Ia (`arXiv:2511.07517`).
- Confirmed exact DADB conventions: reduced Planck mass $M_{\mathrm{Pl}} = (8\pi G_N)^{-1/2}$, dark-quark mass ratio $m_u/m_d = 0.8 \implies \xi = 80/81$, potential $V(\phi) = \Lambda^4[1 - \sqrt{1-\xi\sin^2(\phi/2f)}]$, mass function $A(\phi) = 1 + 2(\sigma_N/m_N)\sqrt{1-\xi\sin^2(\phi/2f)}$, and attractive dark-matter Yukawa coupling $\Delta G/G_N = 2\beta^2 = 2(M_{\mathrm{Pl}} d\ln A/d\phi)^2$.
- Derived the exact inflection-point identity $u_* = \sin^2(\theta_*/2) = (1-\sqrt{1-\xi})/\xi = 9/10$ ($\theta_* = 0.795167\pi$, $S''(\theta_*) = 0$), yielding closed-form peak couplings $(\Delta G/G_N)_{\mathrm{peak}} = 0.03404$ at $(\sigma_N/m_N = 0.033, f = 0.22\,M_{\mathrm{Pl}})$ and $1.648\times 10^{-3}$ at $f = M_{\mathrm{Pl}}$, matching the values quoted in the problem statement to $0.08\%$.

## Phase 2: Coupled Cosmological Background Solver & Dataset Calibration
- Built a vectorized 4th-order RK4 cosmological background solver sampling bare $\omega_N$ (matching `arXiv:2607.16191` Sec. IV.A) and shooting for $\lambda_4 = \Lambda^4/(3 M_{\mathrm{Pl}}^2 H_0^2)$ with an early/late split at $z_{\mathrm{split}} = 45$ so the early evolution ($z \in [45, 10^5]$) is evaluated once per parameter vector.
- **Debugging fixes applied during calibration:**
  1. Initial Hu–Sugiyama drag-epoch formula biased $r_d$ high by $2.4\%$ ($150.65\,\mathrm{Mpc}$ vs Planck $147.09\,\mathrm{Mpc}$), inflating $\chi^2_{\mathrm{DESI}}$. Replaced with Planck/CLASS-calibrated scaling (`z_* = 1089.92, z_d = 1059.94`), bringing $r_d$ to $146.94\,\mathrm{Mpc}$ and reproducing baseline $\chi^2_{\Lambda\mathrm{CDM}} = 24.403$ and $\chi^2_{w_0 w_a} = 10.731$ ($\Delta\chi^2 = -13.67$, $w_0 = -0.781$, $w_a = -0.795$, matching DES-Dovekie Table 6).
  2. Upgraded cumulative comoving-distance and sound-horizon integrals from trapezoidal rule to 4th-order cumulative Simpson quadrature + 8-point Gauss–Legendre early RD+MD tail + cubic Lagrange interpolation, achieving $l_A$ relative accuracy $6.89\times 10^{-7}$ ($f = 1.00\,M_{\mathrm{Pl}}$) and $2.53\times 10^{-5}$ ($f = 0.22\,M_{\mathrm{Pl}}$) vs a $5\times$ finer grid.
  3. Bracketed $\lambda_4$ upward starting from $0.97\,\lambda_{4,\mathrm{hill}}$ with fine spacing near the hilltop threshold to avoid jumping over narrow small-$f$ solutions into spurious rapid vacuum-oscillation branches.

## Phase 3: Exact Nonlinear Spherical Halo-Screening BVP
- Formulated and solved the exact nonlinear spherical BVP in logarithmic radius $u = \ln(r/r_s)$ with Robin outer matching at $60 r_{200}$ across 5 halo mass scales ($10^9$ to $10^{15}\,M_\odot$) and 3 density profiles (NFW, Einasto $\alpha = 0.18$, Burkert).
- Discovered the **inflection-point anti-screening effect**: because halo density always pulls $\theta(r)$ toward $\pi$, whenever $|\theta_0 - \pi| > 0.2048\pi$ the local fifth force is slightly enhanced ($\mathcal{S}_{\mathrm{tot}} > 1$), flipping cleanly to conventional screening ($\mathcal{S}_{\mathrm{tot}} < 1$) for $|\theta_0 - \pi| < 0.2048\pi$ (verified on the $f = 0.30\,M_{\mathrm{Pl}}$, $\theta_0 = 1.0785\pi$ benchmark).
- Mapped the full nonlinear symmetron screening boundary down to $f = 2\times 10^{-4}\,M_{\mathrm{Pl}}$ (MW, $\mathcal{S}_{\mathrm{tot}} = 0.721$) and $f = 10^{-3}\,M_{\mathrm{Pl}}$ (Cluster, $\mathcal{S}_{\mathrm{tot}} = 0.0742$), confirming 100% convergence and proving that nonlinear screening lies 2–3 orders of magnitude below the cosmological posterior.

## Phase 4: Velocity-Dependent Drag, Dynamical Systems, & Linear Growth
- Derived the exact covariant equation of motion from $S_{\mathrm{DM}} = -\int m_N A(\phi)\sqrt{-g_{\mu\nu}dx^\mu dx^\nu}$, identifying the late-time mass-growth braking drag $\mathbf{a}_{\mathrm{drag}} = -(\dot{A}/A)_0 \mathbf{v}_{\mathrm{DM}}$ and showing that its linear-theory equivalent warp coupling $\alpha_{\mathrm{vel}}$ scales linearly in $1/f$—dominating the static $2\beta_0^2 \propto f^{-2}$ force across the entire large-$f$ Mode 2 ridge (reaching $11.3\times$ static at $f = 1.00\,M_{\mathrm{Pl}}$).
- Computed the exact Eisenstein–Hu $P(k)$ correlation ($\rho_{\mathrm{corr}} = 0.630$) and $8\,\mathrm{Mpc}$ template projection ($\mathcal{R}_{\mathrm{proj}} = 1.891$), confirming robustness across $k_{\max} \in [0.2, 1.0]\,\mathrm{Mpc}^{-1}$.
- Quantified Bullet Cluster ($z = 0.296$, including time-dependent coupling reduction in Mode 1, 1PN $(v/c)^2$, scalar dipole radiation, and Chandrasekhar dynamical friction), Sagittarius stream orbital drag, microscopic $2\to 2$ scattering $\sigma_T/m_{\mathrm{DM}} \sim 10^{-72}\text{--}10^{-69}\,\mathrm{cm}^2/\mathrm{g}$, linear sub-horizon growth $f\sigma_8$, DM Euler friction $\Theta_0$, and Sapone–Arratia lensing deficit $\delta_L$.

## Phase 5: Converged 6D Bimodal Posterior Sampling & Full Verification
- Replaced an early importance-sampling prototype (which suffered low $N_{\mathrm{eff}}$ along the thin Planck $l_A$ degeneracy sheet) and a slow per-step IPC stretch-move ensemble with a **zero-IPC 6-core parallel symmetric Differential-Evolution MCMC** (4 independent 160-walker chains for CMB+DESI+DES-Dovekie + 2 independent 160-walker chains for CMB+DESI-only).
- Achieved $\hat{R} \le 1.0053$ across all 6 parameters, 5–9 inter-mode hops per chain, $N = 7{,}610$ equal-weighted CMB+DESI+SN samples, and per-chain stability within $\pm 1.5\%$ on all exclusion metrics.
- Final run of `verify_all.py` completed in $207.9\,\mathrm{s}$ with exit code `0` and `ALL ASSERTIONS PASSED`, establishing the two-tier exclusion verdict ($67.83\%$ static conservative, $81.18\%$ static fiducial, $83.29\%$ joint static+velocity conservative, and $100.00\%$ of all $\Delta\chi^2 \le -8.0$ strong phantom-crossing fits, with best surviving $\Delta\chi^2 = -5.54$, $\Delta\mathrm{AIC} = +0.46 > 0$).


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14383#issuecomment-8212799837) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/11be4a60b19d4213c6a6ce482298d007782af604/problems/cosmology/PC-015570-dadb-dark-fifth-force-test). The previous supernova likelihood used synthetic central values. The new programs read the collaboration files, perform multistart constrained optimization and check a matched LCDM limit with the same background integrator.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14383#issuecomment-8232841663) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/01c176ddb0c8a224092b9e8eb7ef2386c6754fcf/problems/cosmology/PC-015570-dadb-dark-fifth-force-test). I include the reviewer’s zero-coupling control, remove the artificial 0.002 search floor, and refine nuisance coordinates on both sides of the comparison.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
