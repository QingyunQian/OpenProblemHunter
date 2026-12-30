# PC-008881 · Crossover between the $a^7$ law and volume-like scaling of thermal recoil on a gold–silica Janus sphere

[Official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-008881) · Full analytical and non-perturbative full-wave solution

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Summary

We determine the exact radius dependence of the axial nonequilibrium thermal recoil force $F_z(a)$ on a realistic gold–silica ($\mathrm{Au}\text{--}\mathrm{SiO}_2$) Janus sphere at uniform temperature $T' = 300\,\mathrm{K}$ in a $T = 0\,\mathrm{K}$ environment (plus finite-$T$ generalization) from $a = 8\,\mathrm{nm}$ (well below the gold skin depth $\delta_{\mathrm{Au}} \approx 22.5\,\mathrm{nm}$) up to $a = 20\,\mu\mathrm{m}$ ($a > \lambda_T \approx 7.63\,\mu\mathrm{m}$) and the exact asymptotic Fresnel–Kirchhoff geometric-optics limit ($a \to \infty$). Three independent non-perturbative solvers—mesh-free separation-of-variables quasistatic multipole analysis, full-wave axisymmetric spherical-coordinate Nédélec-edge Riccati FEM with overflow-free VSWF DtN ($l_{\mathrm{DtN}} \ge 24$), and independent 2D cylindrical triangular Nédélec-edge FEM—agree to $0.05\%\text{--}0.98\%$ and establish:

1. **Resolution of the VSWF $p_z$ sign discrepancy:** Proves $p_{z;\bar{P}lm,Plm} = +i k a(l,m)$ (verified to $10^{-9}$ by direct Cartesian differentiation and to 10 digits against far-field Poynting momentum flux), showing why Müller & Krüger (2016) Eq. (13) used the conjugated matrix $D^*$ that spuriously cancelled the weak-$\chi$ $a^7$ term into $R^9$, whereas the exact trace recovers Milton, Pourtolami & Kennedy (2024) identically.
2. **Exact non-perturbative $a^7$ law & failure of weak-$\chi$ perturbation theory even at $a = 1\,\mathrm{nm}$:** For $z > 0$ ($\mathrm{SiO}_2$) and $z < 0$ ($\mathrm{Au}$), $F_z^{\mathrm{exact}}(a) = +9.8320 \times 10^{22}\,a^7\,\mathrm{N}$ (**toward silica**, driven by $\mathrm{SiO}_2$ Fröhlich SPhP emission beamed toward gold via capacitive Yagi–Uda scattering). Weak-$\chi$ Born theory gives $C_7^{\mathrm{Born}} = -3.4069 \times 10^{26}\,\mathrm{N/m}^7$ (**wrong sign** and **$3{,}465\times$ overestimate** for $\mathrm{SiO}_2\text{--}\mathrm{Au}$; **$2.40 \times 10^5\times$ overestimate** for Milton's dispersionless toy model).
3. **Persistence of $a^7$ past the gold skin depth up to $a \approx 0.45\,\mu\mathrm{m}$ & Kerker sign reversal at $a^* \approx 1.30\,\mu\mathrm{m}$:** Crossing $\delta_{\mathrm{Au}} \approx 22.5\,\mathrm{nm}$ halves only the $18.5\%$ $E1\text{--}M1$ channel while leaving the $81.5\%$ electrostatic $E1\text{--}E2$ channel intact, producing a gentle $\sim 7\text{--}8\%$ step renormalization to a second $a^7$ plateau ($\alpha_{\mathrm{eff}} \in [6.86, 7.00]$ up to $a \approx 0.45\,\mu\mathrm{m} \approx 20\,\delta_{\mathrm{Au}}$). Above $0.50\,\mu\mathrm{m}$, gold's diamagnetic dipole ($\alpha_M \propto -a^3$) drives $E1\text{--}M1$ strongly negative, peaking $F_z$ at $\approx +5.0\times 10^{-20}\,\mathrm{N}$ ($1.15\,\mu\mathrm{m}$) and reversing sign to gold-directed thrust at $a^* \approx 1.30\,\mu\mathrm{m}$.
4. **Volume-like ($\sim a^3$) regime on $a \in [2, 10]\,\mu\mathrm{m}$ & asymptotic Kirchhoff $a^2$ law:** On $a \in [2, 10]\,\mu\mathrm{m}$, $|F_z|$ grows by $\approx 146 \approx 5^{3.10}$ (mean $\bar\alpha \approx 3.1$) due to rising momentum directivity $|\eta_z| = |F_z|/(P/c)$ ($0.044 \to 0.171$) coupled with optical-depth saturation in $\mathrm{SiO}_2$'s semi-transparent $10\text{--}16\,\mu\mathrm{m}$ window ($44\%$ of $F_z$ at $10\,\mu\mathrm{m}$). Above $10\,\mu\mathrm{m}$, $\alpha_{\mathrm{eff}} \to 2.25$ ($15\text{--}20\,\mu\mathrm{m}$) approaching the exact Fresnel–Kirchhoff area law $F_z^{\mathrm{GO}}(a) = -2.6445\times 10^{-16}(a/10\,\mu\mathrm{m})^2\,\mathrm{N}$ ($\eta_z^{\mathrm{GO}} = -0.3373$; $77.5\%$ reached at $20\,\mu\mathrm{m}$).
5. **Reconciliation of Milton et al. (2024) vs. Reid et al. (2017):** Exact analytical Mie bounds $|F_z| \le P/c$ reconcile our $|F_z(1\,\mu\mathrm{m})| \approx 4.0\times 10^{-20}\,\mathrm{N}$ with Reid et al.'s text/Fig. 2 ($\sim 10^{-20}\,\mathrm{N}$) and show that Fig. 1's ordinates exceed $P_{\mathrm{Janus}}/c$ at $1\,\mu\mathrm{m}$ and $P_{\mathrm{BB,hemi}}/c$ at $10\,\mu\mathrm{m}$ (ideal metal), revealing Milton's $1\,\mu\mathrm{m}$ Born match as an accidental crossing.

## Files & Reproduction

- [proof.md](proof.md): Complete mathematical derivations, Theorems 1–3, Proposition 1, full numerical tables, spectral-band decomposition, material contrasts, and literature reconciliation.
- [verify_all.py](verify_all.py): Self-contained Python + embedded C++17/OpenMP verification script executing all 8 independent validation & full-wave sweep suites (requires `python3`, `numpy`, `scipy`, and `g++` with OpenMP). Run via `OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=1 python3 verify_all.py`.
- [verification_output.txt](verification_output.txt): Complete deterministic output from running `verify_all.py` (all 8 suites passing).
- [log.md](log.md): Chronological research, diagnostic, and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory.
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums of all committed files.

## License

Text and data are released under CC BY 4.0; code is released under Apache-2.0.
