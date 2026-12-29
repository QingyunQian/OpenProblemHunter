# PC-015885: Linearly Polarized Small-$x$ Gluons in a Saturation Parton Shower

- **Physics Commons ID:** `PC-015885` (`PC-15885`)
- **Contributor:** Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
- **Field:** High-energy physics / QCD and hadrons (`high-energy`)
- **Primary Sources:**
  - Y. Shi, S.-Y. Wei, and J. Zhou, *A parton shower generator based on the GLR equation*, Phys. Rev. D 107, 016017 (2023), https://arxiv.org/abs/2211.07174
  - Y. Shi, S.-Y. Wei, and J. Zhou, *Parton shower algorithm with saturation effect*, Phys. Rev. D 108, 096025 (2023), https://arxiv.org/abs/2307.04185
  - A. Metz and J. Zhou, *Distribution of linearly polarized gluons inside a large nucleus*, Phys. Rev. D 84, 051503(R) (2011), https://arxiv.org/abs/1105.1991
  - F. Dominguez, J.-W. Qiu, B.-W. Xiao, and F. Yuan, *On the linearly polarized gluon distributions in the color dipole model*, Phys. Rev. D 85, 045003 (2012), https://arxiv.org/abs/1109.6293
  - F. Dominguez, A. H. Mueller, S. Munier, and B.-W. Xiao, *On the small-$x$ evolution of the color quadrupole and the Weizsäcker-Williams gluon distribution*, Phys. Lett. B 705, 106–111 (2011), https://arxiv.org/abs/1108.1752
  - A. Dumitru, T. Lappi, and V. Skokov, *The distribution of linearly polarized gluons and elliptic azimuthal anisotropy in DIS dijet production at high energy*, Phys. Rev. Lett. 115, 252301 (2015), https://arxiv.org/abs/1508.04438
  - C. Marquet, C. Roiesnel, and P. Taels, *Linearly-polarized small-$x$ gluons in forward heavy-quark pair production*, Phys. Rev. D 97, 014004 (2018), https://arxiv.org/abs/1710.05698
  - P. Caucal, E. Iancu, F. Salazar, and F. Yuan, *Gluon splitting at small $x$: a unified derivation for the JIMWLK, DGLAP and CSS equations*, JHEP 03, 198 (2026), https://arxiv.org/abs/2510.08454
  - P. Caucal and F. Salazar, *Transverse momentum dependent parton distributions at small $x$* (2026), https://arxiv.org/abs/2610.26004
- **Result:** **Full analytical construction and 8-suite deterministic-vs-Monte-Carlo numerical verification (`ALL 8/8 SUITES PASSED`).** We construct a saturation-aware small-$x$ parton-branching framework (both forward and unit-weight backward evolution, fixed and running coupling, plus joint two-stage CSS + GLR resummation) in which each generated emission chain transports a normalized $2\times 2$ transverse spin density matrix (equivalently a bounded linear-polarization degree $r(\mathcal{C}) \in [-1, 1]$), reproducing both the unpolarized ($xG$) and linearly polarized ($xh_1^{\perp g}$) small-$x$ gluon TMDs with zero negative branching probabilities, zero weight explosion, and unweighted exclusive final-state $\cos(2\phi)$ azimuthal asymmetries in $\gamma^*_{L,T} A \to q\bar{q}, Q\bar{Q} + X$.

## Main Results

1. **Exact Positive-Semidefinite MV Initial Correlator (Lemma 1):** Using the IR-regulated McLerran–Venugopalan covariance $\Gamma(r) = \frac{Q_{s0}^2}{2m^2}[1 - mr K_1(mr)]$, we prove via the Bochner–Schoenberg–Schur theorem that $0 < N_{H,\mathrm{WW}}^{\mathrm{MV}}(0, k_\perp) < N_{\mathrm{WW}}^{\mathrm{MV}}(0, k_\perp)$ strictly for all $k_\perp > 0$ (eliminating the $\sim 4\%$ Mulders–Rodrigues positivity violation of naive logarithmic approximations near $k_\perp \sim 5\text{ GeV}$), with universal UV tail $k_\perp^2 N_{\mathrm{WW}}, k_\perp^2 N_{H,\mathrm{WW}}, k_\perp^2 N_D \to Q_{s0}^2 / 2$.
2. **Coupled Nonlinear Polarized GLR Evolution & Positivity Preservation (Theorem 1):** We derive the coupled nonlinear small-$x$ evolution system for $(N, N_H)$ combining eikonal radiative linear polarization ($\alpha = \cos^2\Delta\phi, \beta = \sin^2\Delta\phi$, recovering the exact BFKL Pomeron intercept $4\bar{\alpha}_s\ln 2$ and high-$k_\perp$ saturation $N_H/N \to 1$) with total-number-conserving nonlinear saturation depolarization ($\gamma_{\mathrm{dep}} \ge 0$, calibrated against large-$N_c$ coordinate-space BK + Gaussian WW evolution). We prove exact preservation of the Mulders–Rodrigues bound $|N_H(\eta, k_\perp)| \le N(\eta, k_\perp)$ for every CP-contractive transfer kernel $|\alpha(\Delta\phi)| + |\beta(\Delta\phi)| \le 1$, and exact invariance $N_H \equiv N$ in the dipole sector ($\gamma_{\mathrm{dep}} = 0$).
3. **Exact Forward Polarized Saturation Shower (Theorem 2):** Propagating the $2\times 2$ spin density matrix $\hat{\rho}_m^{ij} = \frac{1}{2}\delta^{ij} + \frac{1}{2}R_{\mathbf{k}_m}^{ij} r_m$ along positive Shi–Wei–Zhou forward histories (with exact local Radon–Nikodym reweighting) is proved unbiased to all orders in emission multiplicity with strict pointwise weight boundedness $|W_{\mathrm{pol}}(\mathcal{C})| \le W_{\mathrm{unpol}}(\mathcal{C})$.
4. **Unit-Weight Backward Polarized Saturation Shower Without Pre-Solving $N_H$ (Theorem 3):** Exact telescoping of the backward non-Sudakov form factor $\Pi(\eta_{m+1}, \eta_m; k_m)$ yields unit-weight (`ESS = 100%`) backward cascades from $(\eta_{\mathrm{hard}}, \mathbf{k}_{\mathrm{hard}})$ to $\eta_0 = 0$. A single forward spin pass from $\eta_0$ to $\eta_{\mathrm{hard}}$ reproduces $N_H(\eta_{\mathrm{hard}}, k_{\mathrm{hard}}) / N(\eta_{\mathrm{hard}}, k_{\mathrm{hard}})$ to $< 0.04\%$ relative error at $\eta = 4.0$ ($\chi^2/\mathrm{dof} = 0.50$) using **zero** pre-solved knowledge of $N_H(\eta > 0, k_\perp)$, including in running-coupling evolution with $\langle n \rangle \approx 9.1$ emissions ($\chi^2/\mathrm{dof} = 1.12$, max rel err $0.133\%$) and signed $\cos(2\Delta\phi) \in [-1, 1]$ transfer ($\chi^2/\mathrm{dof} = 1.01$).
5. **Joint Two-Stage Polarized CSS + GLR Shower & Rao–Blackwell Dominance (Theorem 4):** Extending `arXiv:2307.04185` Sec. III with the exact momentum-space polarized CSS equation (`arXiv:2510.08454` Eq. (B.9)), both step-by-step $\prod_j\cos(2\Delta\phi_j)$ weights and exact $2\times 2$ lab-frame Stokes transport reproduce the exact two-stage PDE ($\chi^2_{\mathrm{step}}/\mathrm{dof} = 1.11$, $\chi^2_{\mathrm{lab}}/\mathrm{dof} = 1.39$) and the physical Sudakov dilution of linear polarization, with rigorously proved variance dominance $\mathrm{Var}(r_{\mathrm{step}}) \le \mathrm{Var}(r_{\mathrm{lab}})$.
6. **Unweighted Exclusive Final-State Dijet & Heavy-Quark Pair $\cos(2\phi)$ Generation (Theorem 5):** Event-by-event contraction of $\hat{\rho}^{ij}(\mathcal{C})$ with the hard spin tensor of $\gamma^*_{L,T} A \to q\bar{q}, Q\bar{Q} + X$ produces a strictly non-negative azimuthal density $p_\lambda(\phi \mid \mathcal{C}) = \frac{1}{2\pi}[1 + \mathcal{A}_\lambda r(\mathcal{C})\cos(2\phi)] \ge 0$, reproducing $v_2^\lambda = \langle\cos(2\phi)\rangle = \frac{1}{2}\mathcal{A}_\lambda(N_H/N)$ across 6 massless and massive charm EIC channels ($\chi^2_{v_2}/\mathrm{dof} = 1.60$, $\chi^2_{\sin 2\phi}/\mathrm{dof} = 0.79$, $\chi^2_{\cos 4\phi}/\mathrm{dof} = 0.51$).

## Files in This Directory

- `proof.md`: Complete, self-contained analytical proof (Lemma 1, Theorems 1–5) and verification summary.
- `verify_all.py`: Self-contained 8-suite verification script (Python 3 standard library + embedded C++17+OpenMP PDE and Monte Carlo shower engine).
- `verification_output.txt`: Full recorded stdout from executing `verify_all.py` (`OVERALL: 8/8 SUITES PASSED`).
- `log.md`: Chronological research, derivation, diagnostic bug-catch, and verification log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted AI session trajectory exported directly from the solver transcript.
- `SHA256SUMS`: SHA-256 checksums for all tracked files in this directory.

## How to Reproduce

```bash
python3 verify_all.py
```

Requires Python 3 and a C++17 compiler (`g++` or `clang++`; uses `-fopenmp` automatically when available).

Text and data are licensed under CC BY 4.0; code is licensed under Apache-2.0.
