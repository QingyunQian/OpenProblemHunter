# Research and Verification Log — PC-005720

## 1. Source Verification and Physics Framing
- Opened and read the full LaTeX source and figures (`Fig01`–`Fig10`) of Kusch, Chomaz, and Kirkby, `arXiv:2610.28621` (*Characterizing supersolid phase transitions in trapped quantum gases with tilted dipoles at finite temperature*), establishing exact $^{164}\mathrm{Dy}$ surfboard parameters ($N = 200{,}000$, $(\nu_x,\nu_y,\nu_z) = (40,20,150)\,\mathrm{Hz}$, $a_{\mathrm{dd}} = 131\,a_0$, $T = 60\,\mathrm{nK}$, magnetic field tilt $\alpha$ in the $x$–$z$ plane) and the crucial **non-monotonic reentrant transition order**: discontinuous triangular at small tilt ($\alpha \lesssim 30^\circ$), continuous stripe at intermediate tilt ($40^\circ \lesssim \alpha \lesssim 60^\circ$), and reentrant multi-stage discontinuous stripe at large tilt ($\alpha \gtrsim 65^\circ$), alongside the triangular-to-stripe boundary softening with increasing $a_s$.
- Also opened and verified Chandrashekara et al. (`arXiv:2608.20327`), Kirkby, Chomaz, and Gasenzer (`arXiv:2604.11603`, SPeGPE formulation), and Wong (`arXiv:2610.12511`, spinodal-controlled freeze-out and thermally seeded nucleation in unitary TWA-eGPE).

## 2. Microscopic Calibration and Solver Engineering
- Evaluated the exact 3D Bogoliubov thermal potential integral Eq. (7) of `arXiv:2610.28621` via 2D Gauss–Legendre quadrature, matching Fig. 2 to 4 significant figures ($H_{\mathrm{T}}(10^{-4})/E_0 = 0.6684, 0.6016, 0.5419$ at $T = 60\,\mathrm{nK}$; $1.4387, 1.2948, 1.1665$ at $T = 100\,\mathrm{nK}$ for $\epsilon_{\mathrm{dd}} = 0.81, 0.90, 0.999$).
- Derived the exact $n \to 0$ closed-form limit $A(a_s, T) = g\,\zeta(3/2)/\lambda_{\mathrm{dB}}^3(T)$ (zero at $T = 0$, matching numerical quadrature within $2\times 10^{-3}$) and exact variational thermal energy density $e_{\mathrm{T}}(n) = \frac{2A}{B^2}[1 - (1 + B\sqrt{n})e^{-B\sqrt{n}}]$.
- Derived and verified to machine precision (`diff = 0.0` at $Z_c \to \infty$ and $\sim 1\%$ against 3D point-dipole interaction of displaced Gaussians at $\alpha = 37^\circ$) the exact tilted-dipole slab-cutoff Fourier kernel decomposed into three static arrays $U_{zz}, U_{xx}, U_{xz}$.
- Built standalone C++17 3D TeGPE / TWA-TeGPE / canonical SPTeGPE solver `dipolar3d_sim.cpp` with runtime `libfftw3f` loading and built-in double-precision mixed-radix (2,3,5) FFT fallback.

## 3. Caught Numerical Pitfalls and Fixes
1. **Imaginary-time droplet stiffness instability:** Fixed-timestep ($\Delta\tau = 0.02\text{--}0.05$) imaginary-time propagation overshot droplet core LHY stiffness when $n_{\max} \to 1500\,\mu\mathrm{m}^{-3}$, causing single-pixel collapse spikes. Fixed via core-stiffness-capped adaptive imaginary timestep $\Delta\tau_{\mathrm{safe}} = \min(\Delta\tau, 0.50 / V_{\mathrm{span}}^{\mathrm{core}})$ with $V_{\mathrm{ref}}$ subtraction and combined energy + $n_{\max}$ convergence criterion, cleanly reproducing `arXiv:2610.28621` Fig. 4–7 across $\alpha \in \{0^\circ, 30^\circ, 50^\circ, 80^\circ, 90^\circ\}$ and $T \in \{0, 60, 100\}\,\mathrm{nK}$.
2. **SPTeGPE Rayleigh–Jeans UV heating:** Initial real-time runs with momentum cutoff $k_{\mathrm{cut}} = 5.5\,\mu\mathrm{m}^{-1}$ and fixed spatial cutoff $E_{\mathrm{cut}} = 18\,E_0$ injected excessive classical Rayleigh–Jeans thermal energy across $\sim 30{,}000$ modes ($\Delta E/N \approx +1.1\,E_0$ at $\alpha = 0^\circ$ and $+4.5\,E_0$ at $\alpha = 80^\circ$). Fixed by band-limiting the stochastic noise $\eta$ to the active roton/collective band $k \le 2.8\,\mu\mathrm{m}^{-1}$ within a $\mu_0$-adaptive spatial envelope $V(\mathbf{r}) \le \mu_0 + 2.5\,E_0$ (while retaining full $k$-space harmonics in deterministic $\Psi$ so sharp droplet profiles are preserved), eliminating UV heating ($E/N$ matches equilibrium to $< 0.2\%$ across all tilts).
3. **Coexistence midpoint vs spinodal edge identification for holds:** Initial $\alpha = 0^\circ$ hold at $a_{\mathrm{hold}} = 91.90\,a_0$ decayed deterministically even at $T_{\mathrm{noise}} = 0$ ($\tau = 56.0\,\mathrm{ms}$ across 4/4 seeds), proving $91.90\,a_0$ lies on the linearly unstable side of the superfluid spinodal. Locating the exact equilibrium energy crossing $a_{\mathrm{eq}} \approx 92.85\,a_0$ and holding inside the true barrier-protected window at $a_{\mathrm{hold}} = 92.55\,a_0$ yielded $0/4$ decays at $T_{\mathrm{noise}} = 0$ over $160\,\mathrm{ms}$ and clean Arrhenius thermal nucleation ($\tau_{\mathrm{MLE}} = 33.3 \to 26.4 \to 15.0\,\mathrm{ms}$ across $T_{\mathrm{noise}} = 30, 60, 100\,\mathrm{nK}$ with constant $\tau_{\mathrm{jump}} \approx 16\text{--}18\,\mathrm{ms}$), while holding at $a_{\mathrm{hold}} = 92.85\,a_0$ demonstrated sustained bimodal coexistence and two-way telegraph switching.

## 4. Production Campaigns Executed
- **Equilibrium & conservation benchmarks:** 9 converged 3D equilibrium sweeps across $\alpha = 0^\circ, 30^\circ, 50^\circ, 80^\circ, 90^\circ$, $T = 0, 60, 100\,\mathrm{nK}$, and $a_s = 89.0, 93.0\,a_0$ tilt sweeps; unitary conservation checks ($|\Delta E/E| \le 1.46 \times 10^{-4}$, $|\Delta N/N| \le 3.37 \times 10^{-5}$); grid consistency $(48,80,24)$ vs $(64,96,32)$ ($0.0004\%$ in $E/N$).
- **Campaign A (66 full 3D real-time $a_s$-ramp trajectories):** 5 matched rates $r \in \{0.03, 0.06, 0.12, 0.25, 0.50\}\,a_0/\mathrm{ms}$ across $\alpha = 0^\circ, 50^\circ, 80^\circ$ (+ 3 rates at $\alpha = 30^\circ$), unitary TWA ($\gamma = 0$) benchmarks, $T \in \{0, 30, 60, 100\}\,\mathrm{nK}$ scan, and $\gamma \in \{0, 0.005, 0.015, 0.04\}$ scan.
- **Campaign B (28 full 3D real-time $\alpha$-ramp trajectories):** 5 matched tilt rates $r_\alpha \in \{0.15, 0.30, 0.60, 1.20, 2.40\}\,^\circ/\mathrm{ms}$ at $a_s = 89.0\,a_0$ and $93.0\,a_0$, plus $T_{\mathrm{noise}} \in \{0, 60, 100\}\,\mathrm{nK}$ and unitary TWA comparisons exposing the open-vs-closed dissipation dichotomy.
- **Campaign C (120+ multi-seed constant-parameter 3D hold trajectories):** Coexistence and Arrhenius nucleation ensembles at $\alpha = 0^\circ$ ($91.90, 92.40, 92.55, 92.85\,a_0$), continuous collapse ensemble at $\alpha = 50^\circ$ ($95.8\,a_0$, 8+8 seeds), reentrant discontinuous hold at $\alpha = 80^\circ$ ($96.8\,a_0$, 6+6 seeds), and morphological holds at $a_s = 89.0\,a_0, \alpha = 60^\circ$ (6+6 seeds) and $a_s = 93.0\,a_0, \alpha = 56^\circ$ (4+4 seeds).

## 5. Independent Verification
- Ran `python3 verify_all.py` covering all 5 independent analytical and live 3D numerical suites and recorded complete output in `verification_output.txt`.
- Verified repository integrity, checksums (`SHA256SUMS`), zero-leak audit, and CI checks (`scripts/check_repo.py`).


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14217#issuecomment-8210781245) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/96fe6bb09eef3e8fb6d1f6412d7e7aba522449c9/problems/atomic-molecular/PC-005720-tilted-dipolar-supersolid-hysteresis). The new audit exposes sensitivity to the rate window and exponent and distinguishes the production hold durations from the shorter tests.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14217#issuecomment-8230729746) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/7b4735c2dc2566685e170e80701dafe1134d5867/problems/atomic-molecular/PC-005720-tilted-dipolar-supersolid-hysteresis). I distinguish requested and observed comparison windows and give the recorded endpoints by noise level and angle.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
