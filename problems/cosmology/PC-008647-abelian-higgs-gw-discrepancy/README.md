# PC-008647 · Origin of the gravitational-wave spectral discrepancy for strongly coupled local strings

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008647/) · [Solution](proof.md) · [Verifier](verify_all.py) · [Output](verification_output.txt) · [Public research log](log.md)

We resolve the physical origin of the core-scale gravitational-wave (GW) spectral peak and Nambu–Goto (NG) mismatch in radiation-dominated Abelian–Higgs lattice simulations at critical coupling ($\beta = m_v^2/m_s^2 = 1$) near $\ln(m_s/H) \approx 5.5$ (`arXiv:2507.00685v2`), using exact analytical theorems, 1D Nielsen–Olesen vortex and bound-mode computations (`src/bps_modes.cpp`), and 3D compact-lattice 5-channel parallel TT GW simulations (`src/ah_gw_solver.cpp`, conserving lattice Gauss's law to $10^{-16}\text{--}10^{-13}$ up to $160^3$).

## Key Findings

1. **Core-localized origin (`96.1%–98.9%`), negligible bulk massive radiation (`0.1%–0.6%`):** Free propagating Higgs and Proca quanta outside string cores ($r_\perp > 3.5\, m_s^{-1}$) contribute $< 0.6\%$ of $\Omega_{\mathrm{GW}}(k_{\mathrm{peak}})$ even when carrying $50\%\text{--}93\%$ of box energy, suppressed incoherently by $(H/m_s)^2 \langle v_{\mathrm{rad}}^4\rangle$.
2. **Exact Rigid-BPS Stress-Tensor Invariance & Derrick–Virial Breathing-Mode Diagnostic:** Smooth rigid BPS string motion locks at every velocity $v \in [0, 1)$ to `S : G : S×G = 34.18% : 17.25% : +48.57%` (`G/S = 0.505`). Radial core breathing / squeezing / bound shape modes ($\omega_b = 0.88175\, m_s$, `arXiv:2611.26013v1`) leave the 2D scalar gradient stress conformally invariant while varying magnetic flux stress at first order ($\propto \lambda^{-2}$), driving a resonant gauge-dominated surge (`f_G@pk = 43.0%–44.5%`, `G/S = 2.7–3.2`) around $k \sim 0.7\text{--}0.9\, m_s$.
3. **Exact Wavenumber Decomposition:** Live 5-channel tracking in scaling networks (`E4_trackNG_b1_N96`, `E3_hi_b1_N160`) recovers pure rigid-BPS NG motion in the IR ($k \le 0.24\, m_s$, coherent residual $3.4\%$), while at the core peak form-factor-filtered NG motion accounts for only $14\%\text{--}25\%$, with $75\%\text{--}86\%$ produced by non-NG core-scale impulsive dissipation (short-lived loop collapses & kinky reconnections giving Weinberg $F_{\mathrm{core}} \propto x^0 |F_{\mathrm{tot}}|^2$) and coherent gauge-core / bound-mode excitations.
4. **Why $\beta = 1$ Fails While $\beta = 0.025$ and Near-Global Succeed:** Exact gauge screening depresses the $\beta = 1$ IR plateau by $4.6\times\text{--}7.6\times$ while shrinking the magnetic flux tube opens a $10.4\times\text{--}27.3\times$ wider transverse form-factor window $|F_{\mathrm{tot}}(k/m_s;\beta)|^2$ across $k/m_s \in [0.7, 1.0]$.
5. **Predictive Two-Component Model & Large-$(m_s/H)$ Verdict:** Our RD-integrated two-component model reproduces `arXiv:2507.00685v2` Fig. 2 at $\ln(m_s/H) = 5.5$ with $f_{\mathrm{diff}} = 0.0342$ (vs. $0.147\text{--}0.158$ pure NG) and automatically shifts the peak back to the IR ($f_{\mathrm{diff}} = 0.0246$) for $\beta = 0.025$. While the secondary UV shoulder at $k \gtrsim 2.5\, m_s$ is a lattice artifact, the primary peak at $k \approx (0.45\text{--}0.80)\, m_s$ is continuum- and volume-converged and persists at large $m_s/H$ as an $O((G\mu)^2 \xi f_{\mathrm{core}})$ UV feature separated from the horizon-scale NG peak by $m_s/H$; in the observable IR band $H \ll k \ll m_s$, persistence is governed strictly by whether macroscopic loops transition from $t_{\mathrm{life}} \propto L^1$ particle decay to GW-dominated decay (enhancing the NG plateau by $(G\mu)^{-3/2}$).

## Reproduction

Run `python3 verify_all.py` from this directory (requires Python 3 standard library and `g++` with C++17 and OpenMP; set `AH_VERIFY_THREADS` to control CPU thread count). It compiles `src/bps_modes.cpp` and `src/ah_gw_solver.cpp` from scratch and executes all 7 live analytical and 3D lattice verification checks. Compare with [verification_output.txt](verification_output.txt).

## Directory Contents

- [proof.md](proof.md) — Complete analytical theorems, 3D isolated-loop and RD-network decomposition tables, two-component RD-integral model, and asymptotic large-$(m_s/H)$ verdict.
- [src/bps_modes.cpp](src/bps_modes.cpp) — Exact 1D Nielsen–Olesen vortex, BPS bound-mode EFT coupling, and transverse form-factor solver.
- [src/ah_gw_solver.cpp](src/ah_gw_solver.cpp) — Zero-dependency C++17 + OpenMP 3D compact-lattice Abelian–Higgs + 5-channel parallel TT GW solver.
- [verify_all.py](verify_all.py) — Self-contained 7-check live verification and replay suite.
- [verification_output.txt](verification_output.txt) — Saved verbatim output of `python3 verify_all.py`.
- [log.md](log.md) — Public research log documenting hypotheses, controls, bugs caught, and convergence checks.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted AI session trajectory.
- [SHA256SUMS](SHA256SUMS) — SHA-256 checksums of all tracked files in this directory.

Text and data CC BY 4.0. Code Apache-2.0.
