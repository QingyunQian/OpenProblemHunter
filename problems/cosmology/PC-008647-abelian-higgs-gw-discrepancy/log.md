# Research Log — PC-008647

## 1. Literature Verification & Exact Problem Anchoring

- Opened and verified the full text and high-resolution figures of **Zhao, Bian & Shu (`arXiv:2507.00685v2`)**, **Alameda-Calvo et al. (`arXiv:2611.26013v1`)**, **Baeza-Ballesteros, Copeland, Figueroa & Lizarraga (`arXiv:2408.02364v2`)**, **Dimitriou, Figueroa, Simakachorn & Zaldívar (`arXiv:2508.05395v2`)**, **Figueroa, Hindmarsh, Lizarraga & Urrestilla (`arXiv:2007.03337v1`)**, **Hindmarsh et al. (`arXiv:1703.06696v3`, `2103.16248v1`)**, **Matsunami et al. (`arXiv:1903.05102v2`)**, and **Blanco-Pillado et al. (`arXiv:2302.03717v2`)**.
- Caught an initial attribution discrepancy in the prompt metadata: `arXiv:2507.00685v2` is authored by **Zizhuo Zhao, Ligong Bian, and Jing Shu**, whereas Baeza-Ballesteros et al. authored the isolated local-loop study `arXiv:2408.02364v2` (and global-loop study `arXiv:2308.08456`). All citations and numerical comparisons in `proof.md` use strictly verified paper metadata and figures.
- Inspected the exact `arXiv:2507.00685v2` model conventions ($m_s = \sqrt{\lambda} v$, $m_v = \sqrt{2} e v$, $\beta = 2e^2/\lambda$, $e \in \{0.0005, 0.05, \sqrt{\lambda/2}\}$, $\ln(m_s/H) = 5.5$), Table I ($f_{\mathrm{diff}} = 0.043, 0.035, 0.147\text{--}0.158$), Fig. 2 ($k^{+0.92}$ rise, core peak $k/m_s \approx 0.5$, $k^{-1.49}$ UV decay), Fig. 8 (flat transfer function $F(x) \propto x^0$ up to $x \approx 0.5\, m_s/H$ for $e = \sqrt{\lambda/2}$), and Fig. 9 right (primary $k \approx 0.5\, m_s$ peak converged between $d\tilde x = 0.1$ and $0.05$, while the secondary $k \approx 3\, m_s$ bump is a lattice artifact).

## 2. Analytical & 1D Vortex Breakthroughs (`src/bps_modes.cpp`)

- Implemented an exact 4th-order Runge–Kutta BPS shooting solver and a fast $2\times 2$ block-tridiagonal Newton–Raphson general-$\beta$ Nielsen–Olesen solver (replacing an initial single-threaded SOR solver that converged too slowly).
- Reproduced all `arXiv:2611.26013v1` worldsheet EFT parameters to 4–7 significant digits ($\omega_b/m_s = 0.88174542$, $\kappa_S = 1.201041$, $\kappa_V = 2.724235$, exact identity $\omega_b \kappa_V / 2 = \kappa_S$, $\kappa_\Omega = -1.951599$, $g_{SV} = 0.086472$) and exact BPS energy fractions ($f_D = 0.584647$, $f_B = f_V = 0.207677$).
- Proved **Theorem 1A** (exact velocity-independent rigid-BPS TT stress partition `S : G : S×G = 34.18% : 17.25% : +48.57%`, `G/S = 0.5047`), **Theorem 1B** (exact Derrick–Virial breathing-mode theorem: 2D conformal invariance of $\int |D_\perp\phi|^2 \propto \lambda^0$ + TT trace cancellation of $V(\phi)$ vs. magnetic flux-conservation scaling $\int B_z^2 \propto \lambda^{-2}$, explaining why core breathing/compression drives a gauge-dominated GW surge), and **Theorem 1C** (exact Bogomol'nyi quadrupole cancellation $F_{m=2} \equiv 0$ at $\beta = 1$ and the $10.4\times\text{--}27.3\times$ wider UV transparency window $|F_{\mathrm{tot}}(\beta=1)|^2/|F_{\mathrm{tot}}(\beta=0.025)|^2$ at $k/m_s \in [0.7, 1.0]$).

## 3. 3D Compact-Lattice 5-Channel Solver & Bug Fixes (`src/ah_gw_solver.cpp`)

- Built a zero-dependency C++17 + OpenMP 3D compact-$U(1)$ Abelian–Higgs + 5-channel parallel TT GW solver with exact mixed-radix (2, 3, 5) 3D FFT (Parseval & inverse accuracy $\sim 10^{-15}$), exact symplectic Gauss-law conservation ($10^{-16}\text{--}10^{-13}$), and exact 3D periodic Euclidean distance-transform core masking.
- **Bugs caught and resolved during development:**
  1. Initial naive periodic superposition of isolated loops/vortices leaked $E_{\mathrm{rad}} \sim 10^3$ at boundaries; fixed using a smooth $C^2$ radial dipole envelope $h_{\mathrm{env}}$ with $\mathbf{A} = h_{\mathrm{env}}\mathbf{A}_{\mathrm{core}} + \theta_{\mathrm{dip}}\nabla h_{\mathrm{env}}$, reducing initial bulk radiation to $< 0.7\%$.
  2. In `build_vortex_1d`, very small $\beta = 2.5\times 10^{-6}$ had $r_v \gg r_{\max} = 60$, distorting the tracked-NG tension normalization (used only for channel 5 in near-global runs); fixed cleanly by switching to the global vortex boundary condition for $\beta < 10^{-3}$.
  3. In compact `vortex_test` boxes, `r_in = sep + 3.5` could exceed `r_out = 0.48 L`; fixed by clamping `r_in = min(r_out - 1.2, sep + 3.5)`.
  4. An initial expanding vortex pair control (`D3_vortex_exp_b1`) started with $d m_s(\tau_0) = 1.54$, causing immediate core overlap and annihilation; repeated cleanly at $d m_s(\tau_0) = 5.63$ (`E_vortex_exp_s1` vs. `E_vortex_exp_s0`), confirming that physical $s=1$ comoving core compression rings the breathing mode (`G/S = 0.88` vs. `0.51` in PRS `s=0`).
  5. Verified that small-box run `C2_box_N64` ($L = 10.24 < \tau_{\mathrm{fin}} = 12.52$) annihilated all strings before the final snapshot, confirming that $L > \tau_{\mathrm{fin}}$ is required to preserve the scaling core peak.

## 4. Key Falsification & Systematic Controls

- **Ruled out bulk massive radiation:** Across all $\beta = 1$ networks (`B1`, `B2`, `C1`, `D4`, `D5`, `E3`, `E4`), bulk radiation outside $r_\perp > 3.5\, m_s^{-1}$ produces only $0.1\%\text{--}0.6\%$ of $\Omega_{\mathrm{GW}}(k_{\mathrm{peak}})$, even when carrying $50\%\text{--}93\%$ of total box energy.
- **Ruled out initial-condition transients:** Quantum IC (`B1_rd_q_b1`), cooled broken-phase IC (`B2_rd_cool_b1`), relaxed $m_s/H_0 = 1$ IC (`D5_relax_b1_N96`), and early vs. late GW turn-on (`C6_qcut_early_b1` vs. `C6_qcut_late_b1`, `E4_trackNG_b1_N96` with `gw_start = 180`) all produce the same core-scale peak and gauge-core signature.
- **Ruled out mask & stencil artifacts:** Core-mask radius scan $R_c m_s \in \{2.5, 3.5, 5.0\}$ (`C7_mask_Rc25/50`: `Core@pk = 91.7% / 96.6% / 99.7%`), Higgs-depletion mask (`C3_mask_higgs`), and forward vs. centered clover $T_{ij}$ (`C3_tij_fwd` vs. `B2_rd_cool_b1`, agreeing to $0.1\%\text{--}0.2\%$) all confirm robustness.
- **Verified continuum & volume convergence:** Across $64^3$ ($\delta = 0.90$), $96^3$ ($\delta = 0.60$), $128^3$ ($L = 20.48, \delta = 0.60$), and $160^3$ ($L = 20.00, \delta = 0.55$), the peak location ($k_{\mathrm{pk}}/m_s = 0.73\text{--}0.77$), amplitude, `Core@pk = 96.1%–97.0%`, `Rad@pk = 0.1%–0.4%`, and `G@pk = 43.3%–44.5%` are all converged.
- **Isolated physical $s=1$ vs. PRS $s=0$ effects:** Constant-comoving-width PRS $s=0$ (`C5_prs_b1`, `D6_prs_hi_b1_N128`) still exhibits a core-scale peak (`k_pk/m_s = 0.55–0.76`, `UV/IR = 1.49–2.26`) from impulsive core dissipation/loop collapse alone, while physical $s=1$ (conformally invariant, undamped Maxwell fields) adds coherent gauge-core / bound-mode amplification (`G@pk: 19% -> 44%`, `UV/IR: 2.3 -> 5.8`).

## 5. Predictive Model & Verification Suite

- Derived and calibrated the RD-integrated two-component model (Theorem 3), reducing Zhao–Bian–Shu `f_diff` at $\ln(m_s/H) = 5.5$ from `0.147–0.158` (pure NG) to `0.0342` (pure $H^3$ scaling) while automatically shifting the peak back to the IR (`f_diff = 0.0246`) for $\beta = 0.025$ using only the zero-parameter Nielsen–Olesen form factor $|F_{\mathrm{tot}}|^2$ and tension ratio.
- Packaged the self-contained 7-check live verification suite (`verify_all.py`) reproducing all core analytical, isolated-loop, bound-mode, expanding-network, PRS-control, and model-fit claims from scratch.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15476#issuecomment-8232580110) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/4c832a8baca302307a02270c469b087f29f87807/problems/cosmology/PC-008647-abelian-higgs-gw-discrepancy). I redigitized the black line, optimized the normalization analytically, and withdraw the origin fractions, parameter-free claim and former numerical fits.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
